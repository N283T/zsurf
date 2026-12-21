//! Solvent excluded surface: area and enclosed volume.
//!
//! Let `U` be the union of the open SAS balls `B(a_i, R_i)`, `R_i = r_i + p`,
//! and `F` its complement (admissible probe centres). The excluded region is
//! `X = {x : dist(x, F) >= p}` and the SES is its boundary, the level set
//! `dist(x, F) = p`. Every point x of the shell `U \ X` has a nearest point
//! q of F on the boundary of U, in one of three kinds of features:
//!
//! - an exposed sphere patch of ball i: x lies on the inward normal at q;
//! - an exposed arc of the circle where spheres i and j meet: x lies in the
//!   wedge between the directions from q to a_i and to a_j;
//! - a vertex on spheres i, j and k: x lies in the cone spanned by the
//!   directions from q to a_i, a_j and a_k.
//!
//! Each feature `f` sweeps a region `N_f` (its normal directions out to depth
//! p); `x = q + t w` belongs to the shell part of f exactly when no point of
//! F is nearer than t. Along one ray that holds on an interval `[0, t*]`
//! (if y in F is nearer than t at depth t, it is nearer at every larger
//! depth), so for each direction of a feature:
//!
//!     SES area   += [t* = p] * (area element at depth p)
//!     shell vol  += integral_0^{t*} (volume element) dt
//!
//! and `volume(X) = volume(U) - shell volume`. On sphere patches `t* = p`
//! always (the ray stays inside ball i). On arcs and vertices `t* = p` too
//! unless another feature comes close; then the patch is "trimmed" (probe
//! overlaps, spindle tori). A certificate proven in `proofs/` decides which
//! arcs and vertices cannot be trimmed: a point of the torus wedge in the
//! triangle of the two atom centres and the probe centre, or of the reentrant
//! cap in the tetrahedron of the three atom centres and the probe centre, has
//! that probe centre as a nearest point of F. Those patches use closed forms;
//! the others are integrated numerically with the exact `t*` from
//! `field.Field`.

const std = @import("std");
const Allocator = std.mem.Allocator;
const ztopo = @import("ztopo");
const geom = @import("geom.zig");
const Vec3 = geom.Vec3;
const skeleton = @import("skeleton.zig");
const Skeleton = skeleton.Skeleton;
const Circle = skeleton.Circle;
const Arc = skeleton.Arc;
const field_mod = @import("field.zig");
const Field = field_mod.Field;

const pi = std.math.pi;

pub const Options = struct {
    /// Edge length (Angstrom) of quadrature cells on trimmed patches.
    cell: f64 = 0.2,
    /// Extra levels of refinement where a cell meets a trimming curve.
    refine: u8 = 3,
    /// Sampling step (Angstrom) of the conservative arc distance bounds.
    sample: f64 = 0.1,
    /// Compute per-atom areas.
    per_atom: bool = true,
    /// Integrate every toroidal and reentrant patch numerically, as if the
    /// certificate had failed (for validating the closed forms and the
    /// certificate).
    force_trim: bool = false,
    /// Ignore trimming altogether (the classical patches without
    /// singularity handling; for diagnostics only, wrong where probes
    /// overlap or tori are spindles).
    naive: bool = false,
    /// Number of worker threads for the per-patch loop (1 = single-threaded,
    /// 0 = auto CPU count). Output is bit-for-bit identical for any count.
    threads: usize = 1,
};

pub const Counts = struct {
    arcs: u32 = 0,
    vertices: u32 = 0,
    trimmed_arcs: u32 = 0,
    trimmed_vertices: u32 = 0,
    spindle_arcs: u32 = 0,
};

pub const Result = struct {
    area: f64,
    volume: f64,
    convex_area: f64,
    toroidal_area: f64,
    reentrant_area: f64,
    sas_area: f64,
    sas_volume: f64,
    counts: Counts,
    /// SES area per atom (convex patch, plus the parts of toroidal and
    /// reentrant patches nearer to its surface than to the other contacting
    /// atoms). Empty unless `Options.per_atom`.
    atom_area: []f64,

    pub fn deinit(self: *Result, allocator: Allocator) void {
        allocator.free(self.atom_area);
        self.* = undefined;
    }
};

pub const Error = skeleton.Error || ztopo.measure.BallsError;

pub fn compute(allocator: Allocator, centers: []const Vec3, radii: []const f64, probe: f64, options: Options) Error!Result {
    const n = centers.len;
    var sk = try skeleton.build(allocator, centers, radii, probe);
    defer sk.deinit(allocator);

    // Exact union of SAS balls (ztopo).
    const weights = try allocator.alloc(f64, n);
    defer allocator.free(weights);
    for (sk.big, weights) |b, *w| w.* = b * b;
    var sas = try ztopo.measure.unionOfBallsOf(allocator, centers, weights);
    defer sas.deinit(allocator);

    var fld = try Field.init(allocator, &sk);
    defer fld.deinit(allocator);

    const atom_area = try allocator.alloc(f64, if (options.per_atom) n else 0);
    errdefer allocator.free(atom_area);
    @memset(atom_area, 0.0);

    var res: Result = .{
        .area = 0,
        .volume = 0,
        .convex_area = 0,
        .toroidal_area = 0,
        .reentrant_area = 0,
        .sas_area = sas.area,
        .sas_volume = sas.volume,
        .counts = .{ .arcs = @intCast(sk.arcs.len), .vertices = @intCast(sk.vertices.len) },
        .atom_area = atom_area,
    };

    var shell: f64 = 0.0;
    // Convex patches: the exposed SAS patch scaled to the atom sphere; the
    // shell under it is the radial layer between R and r.
    for (0..n) |i| {
        const big = sk.big[i];
        if (big <= 0.0) continue;
        const a_sas = sas.atom_area[i];
        const r = radii[i];
        const a = a_sas * (r / big) * (r / big);
        res.convex_area += a;
        if (options.per_atom) atom_area[i] += a;
        shell += a_sas * (big * big * big - r * r * r) / (3.0 * big * big);
    }

    const arc_outs = try allocator.alloc(ArcOut, sk.arcs.len);
    defer allocator.free(arc_outs);
    const vertex_outs = try allocator.alloc(VertexOut, sk.vertices.len);
    defer allocator.free(vertex_outs);

    const total_patches = sk.arcs.len + sk.vertices.len;
    const requested_threads: usize = if (options.threads == 0)
        (if (total_patches >= 64) (std.Thread.getCpuCount() catch 1) else 1)
    else
        options.threads;
    const n_workers: usize = @min(requested_threads, @max(@as(usize, 1), total_patches));

    if (n_workers <= 1) {
        var ctx: Ctx = .{ .allocator = allocator, .sk = &sk, .fld = &fld, .options = options };
        defer ctx.deinit();
        for (sk.arcs, arc_outs) |arc, *out| out.* = try ctx.torus(arc);
        for (0..sk.vertices.len) |vi| vertex_outs[vi] = try ctx.reentrant(@intCast(vi));
    } else {
        var next_arc = std.atomic.Value(usize).init(0);
        var next_vertex = std.atomic.Value(usize).init(0);
        var failed = std.atomic.Value(bool).init(false);
        const Shared = struct {
            allocator: Allocator,
            sk: *const Skeleton,
            fld: *const Field,
            options: Options,
            arc_outs: []ArcOut,
            vertex_outs: []VertexOut,
            next_arc: *std.atomic.Value(usize),
            next_vertex: *std.atomic.Value(usize),
            failed: *std.atomic.Value(bool),

            fn run(s: *const @This()) void {
                var ctx: Ctx = .{ .allocator = s.allocator, .sk = s.sk, .fld = s.fld, .options = s.options };
                defer ctx.deinit();
                const chunk: usize = 16;
                while (!s.failed.load(.acquire)) {
                    const start = s.next_arc.fetchAdd(chunk, .monotonic);
                    if (start >= s.sk.arcs.len) break;
                    const end = @min(start + chunk, s.sk.arcs.len);
                    for (start..end) |idx| {
                        s.arc_outs[idx] = ctx.torus(s.sk.arcs[idx]) catch {
                            s.failed.store(true, .release);
                            return;
                        };
                    }
                }
                while (!s.failed.load(.acquire)) {
                    const start = s.next_vertex.fetchAdd(chunk, .monotonic);
                    if (start >= s.sk.vertices.len) break;
                    const end = @min(start + chunk, s.sk.vertices.len);
                    for (start..end) |vi| {
                        s.vertex_outs[vi] = ctx.reentrant(@intCast(vi)) catch {
                            s.failed.store(true, .release);
                            return;
                        };
                    }
                }
            }
        };
        const shared: Shared = .{
            .allocator = allocator,
            .sk = &sk,
            .fld = &fld,
            .options = options,
            .arc_outs = arc_outs,
            .vertex_outs = vertex_outs,
            .next_arc = &next_arc,
            .next_vertex = &next_vertex,
            .failed = &failed,
        };
        const spawned = try allocator.alloc(std.Thread, n_workers - 1);
        defer allocator.free(spawned);
        var n_spawned: usize = 0;
        defer for (spawned[0..n_spawned]) |t| t.join();
        for (spawned) |*slot| {
            slot.* = std.Thread.spawn(.{}, Shared.run, .{&shared}) catch break;
            n_spawned += 1;
        }
        shared.run();
        for (spawned[0..n_spawned]) |t| t.join();
        n_spawned = 0;
        if (failed.load(.acquire)) return error.OutOfMemory;
    }

    // Reduce in exact sequential index order so results are bit-for-bit
    // identical regardless of thread count.
    for (sk.arcs, arc_outs) |arc, out| {
        const c = sk.circles[arc.circle];
        if (out.spindle) res.counts.spindle_arcs += 1;
        if (out.trimmed) res.counts.trimmed_arcs += 1;
        res.toroidal_area += out.area;
        shell += out.vol;
        if (options.per_atom) {
            atom_area[c.i] += out.atom_i;
            atom_area[c.j] += out.atom_j;
        }
    }
    for (sk.vertices, vertex_outs) |vx, out| {
        if (out.trimmed) res.counts.trimmed_vertices += 1;
        res.reentrant_area += out.area;
        shell += out.vol;
        if (options.per_atom) {
            for (vx.balls, out.atoms) |b, a| atom_area[b] += a;
        }
    }

    res.area = res.convex_area + res.toroidal_area + res.reentrant_area;
    res.volume = sas.volume - shell;
    return res;
}

/// Torus geometry of an arc's circle.
const Torus = struct {
    c: Circle,
    /// Contact angles of atom i and atom j, and the range [lo, hi].
    psi_i: f64,
    psi_j: f64,
    lo: f64,
    hi: f64,

    fn of(sk: *const Skeleton, c: Circle) Torus {
        const psi_i = std.math.atan2(-c.h, c.rho);
        const psi_j = std.math.atan2(c.d - c.h, c.rho);
        _ = sk;
        return .{ .c = c, .psi_i = psi_i, .psi_j = psi_j, .lo = @min(psi_i, psi_j), .hi = @max(psi_i, psi_j) };
    }

    fn dir(self: Torus, theta: f64, psi: f64) Vec3 {
        return geom.add(geom.scale(self.c.radial(theta), -@cos(psi)), geom.scale(self.c.e, @sin(psi)));
    }

    fn maxCos(self: Torus) f64 {
        if (self.lo <= 0.0 and self.hi >= 0.0) return 1.0;
        return @max(@cos(self.lo), @cos(self.hi));
    }
};

fn angle(x: Vec3, y: Vec3) f64 {
    return std.math.atan2(geom.norm(geom.cross(x, y)), geom.dot(x, y));
}

/// Angular distance from unit u to the minor great-circle arc a..b.
fn angDistToArc(u: Vec3, a: Vec3, b: Vec3) f64 {
    const nn = geom.cross(a, b);
    const nl = geom.norm(nn);
    if (nl < 1e-14) return @min(angle(u, a), angle(u, b));
    const nrm = geom.scale(nn, 1.0 / nl);
    const un = geom.dot(u, nrm);
    const up = geom.axpy(u, -un, nrm);
    const upl = geom.norm(up);
    if (upl < 1e-14) return pi / 2.0;
    if (geom.dot(geom.cross(a, up), nrm) >= 0.0 and geom.dot(geom.cross(up, b), nrm) >= 0.0) {
        return std.math.atan2(@abs(un), upl);
    }
    return @min(angle(u, a), angle(u, b));
}

/// Angular distance from unit u to the spherical triangle t (0 inside).
fn angDistToTriangle(u: Vec3, t: [3]Vec3) f64 {
    const s: f64 = if (geom.dot(t[0], geom.cross(t[1], t[2])) >= 0.0) 1.0 else -1.0;
    if (s * geom.dot(u, geom.cross(t[0], t[1])) >= 0.0 and
        s * geom.dot(u, geom.cross(t[1], t[2])) >= 0.0 and
        s * geom.dot(u, geom.cross(t[2], t[0])) >= 0.0) return 0.0;
    return @min(angDistToArc(u, t[0], t[1]), @min(angDistToArc(u, t[1], t[2]), angDistToArc(u, t[2], t[0])));
}

/// V(t, psi) = integral_0^t s |rho - s cos psi| ds
fn torusShell(rho: f64, t: f64, psi: f64) f64 {
    const k = @cos(psi);
    const F = struct {
        fn f(r: f64, kk: f64, s: f64) f64 {
            return r * s * s / 2.0 - kk * s * s * s / 3.0;
        }
    };
    if (k <= 0.0 or rho - t * k >= 0.0) return F.f(rho, k, t);
    const s0 = rho / k;
    return 2.0 * F.f(rho, k, s0) - F.f(rho, k, t);
}

/// Degree-2 triangle rule: three interior points, weight 1/3 each.
const quad2 = [3][3]f64{
    .{ 2.0 / 3.0, 1.0 / 6.0, 1.0 / 6.0 },
    .{ 1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0 },
    .{ 1.0 / 6.0, 1.0 / 6.0, 2.0 / 3.0 },
};

const ArcOut = struct {
    vol: f64 = 0.0,
    area: f64 = 0.0,
    atom_i: f64 = 0.0,
    atom_j: f64 = 0.0,
    spindle: bool = false,
    trimmed: bool = false,
};

const VertexOut = struct {
    vol: f64 = 0.0,
    area: f64 = 0.0,
    atoms: [3]f64 = .{ 0.0, 0.0, 0.0 },
    trimmed: bool = false,
};

const Ctx = struct {
    allocator: Allocator,
    sk: *const Skeleton,
    fld: *const Field,
    options: Options,
    scratch: std.ArrayList(u32) = .empty,
    scratch2: std.ArrayList(u32) = .empty,
    /// Vertex positions near the patch being integrated.
    local: std.ArrayList(Vec3) = .empty,
    /// Features near the patch being integrated, for the field.
    near: Field.Local = .{},

    fn deinit(self: *Ctx) void {
        self.scratch.deinit(self.allocator);
        self.scratch2.deinit(self.allocator);
        self.local.deinit(self.allocator);
        self.near.deinit(self.allocator);
    }

    fn tol(self: *const Ctx) f64 {
        return 1e-9 * self.sk.scale;
    }

    /// Largest depth in [0, cap] along the ray o + t w at which no point of F
    /// is nearer than t. With cap = 2p, `t* = min(result, p)` and
    /// `result - p` changes sign where the patch is trimmed, which lets the
    /// quadrature place the trimming curve by interpolation.
    ///
    /// Known points of F give upper bounds in closed form: y is nearer than
    /// t to o + t w exactly when t > |y - o|^2 / (2 w.(y - o)). The bounds
    /// come from the vertices in `self.local` and the opposite point `opp`
    /// of a spindle torus. The exact field then confirms the bound with one
    /// evaluation (t* is the bound when nothing of F is nearer there, since
    /// t* is at most the bound and the predicate is monotone); otherwise it
    /// is found by bisection below the bound.
    fn tStar(self: *const Ctx, o: Vec3, w: Vec3, opp: ?Vec3, cap: f64) f64 {
        const p = self.sk.probe;
        const tl = self.tol();
        var t = cap;
        for (self.local.items) |y| {
            const d = geom.sub(y, o);
            const dd = geom.norm2(d);
            if (dd <= tl * tl) continue;
            const s = geom.dot(w, d);
            if (s > 0.0) t = @min(t, dd / (2.0 * s));
        }
        if (opp) |y| {
            const d = geom.sub(y, o);
            const s = geom.dot(w, d);
            if (s > 0.0) t = @min(t, geom.norm2(d) / (2.0 * s));
        }
        if (self.fld.distanceIn(geom.axpy(o, t, w), t, &self.near) >= t - tl) return t;
        var lo: f64 = 0.0;
        var hi: f64 = t;
        var it: u32 = 0;
        while (it < 48 and hi - lo > 1e-12 * (1.0 + p)) : (it += 1) {
            const mid = 0.5 * (lo + hi);
            if (self.fld.distanceIn(geom.axpy(o, mid, w), mid, &self.near) >= mid - tl) lo = mid else hi = mid;
        }
        return lo;
    }

    /// Fill `self.local` with the vertices within `radius` of `center`.
    fn gatherLocal(self: *Ctx, center: Vec3, radius: f64) Allocator.Error!void {
        self.local.clearRetainingCapacity();
        self.scratch2.clearRetainingCapacity();
        try self.fld.vertices.collect(self.allocator, center, radius, &self.scratch2);
        for (self.scratch2.items) |y| {
            const pos = self.sk.vertices[y].pos;
            if (geom.dist(pos, center) < radius) try self.local.append(self.allocator, pos);
        }
    }

    fn nearestSlot(self: *const Ctx, x: Vec3, atoms: []const u32) usize {
        var best: usize = 0;
        var bd = std.math.inf(f64);
        for (atoms, 0..) |k, idx| {
            const dd = geom.dist(x, self.sk.centers[k]) - self.sk.radii[k];
            if (dd < bd) {
                bd = dd;
                best = idx;
            }
        }
        return best;
    }

    // ---------------------------------------------------------------- tori

    fn torus(self: *Ctx, arc: Arc) Allocator.Error!ArcOut {
        const sk = self.sk;
        const p = sk.probe;
        const c = sk.circles[arc.circle];
        const tor = Torus.of(sk, c);
        const dtheta = arc.t1 - arc.t0;
        const spindle = c.rho < p * tor.maxCos();
        var out: ArcOut = .{ .spindle = spindle };

        if (self.options.naive or (!spindle and !self.options.force_trim)) {
            const s_lo = @sin(tor.lo);
            const s_hi = @sin(tor.hi);
            const area = p * dtheta * (c.rho * (tor.hi - tor.lo) - p * (s_hi - s_lo));
            out.area = area;
            if (self.options.per_atom) {
                // Split at the angle where the surface is equally far from
                // both atom surfaces (independent of theta).
                const ps = self.splitPsi(tor);
                const a_i = p * dtheta * (c.rho * @abs(ps - tor.psi_i) - p * @abs(@sin(ps) - @sin(tor.psi_i)));
                const a_j = area - a_i;
                out.atom_i = a_i;
                out.atom_j = a_j;
            }
            out.vol = dtheta * (c.rho * p * p / 2.0 * (tor.hi - tor.lo) - p * p * p / 3.0 * (s_hi - s_lo));
            return out;
        }

        out.trimmed = true;
        try self.gatherLocal(c.o, c.rho + 2.0 * p);
        try self.fld.gather(self.allocator, c.o, c.rho + 2.0 * p, 2.0 * p, &self.near);

        // Directions with p cos(psi) <= rho never cross the axis, and there
        // nothing of F is nearer than the circle (two-ball argument), so
        // t* = p in closed form. Only |psi| < psi_s can be trimmed.
        const psi_s = if (c.rho >= p) 0.0 else std.math.acos(c.rho / p);
        const cut_lo = std.math.clamp(-psi_s, tor.lo, tor.hi);
        const cut_hi = std.math.clamp(psi_s, tor.lo, tor.hi);
        for ([2][2]f64{ .{ tor.lo, cut_lo }, .{ cut_hi, tor.hi } }) |r| {
            if (!(r[1] > r[0])) continue;
            const a_r = p * dtheta * (c.rho * (r[1] - r[0]) - p * (@sin(r[1]) - @sin(r[0])));
            out.area += a_r;
            out.vol += dtheta * (c.rho * p * p / 2.0 * (r[1] - r[0]) - p * p * p / 3.0 * (@sin(r[1]) - @sin(r[0])));
            if (self.options.per_atom) {
                // Assign by the nearer contact (psi_i or psi_j end).
                const mid = 0.5 * (r[0] + r[1]);
                if (@abs(mid - tor.psi_i) < @abs(mid - tor.psi_j)) out.atom_i += a_r else out.atom_j += a_r;
            }
        }
        if (cut_hi > cut_lo) {
            const cell = self.options.cell;
            const nt: usize = @max(2, @as(usize, @intFromFloat(@ceil((c.rho + p) * dtheta / cell))));
            const np: usize = @max(2, @as(usize, @intFromFloat(@ceil(p * (cut_hi - cut_lo) / cell))));
            const vals = try self.allocator.alloc(f64, (nt + 1) * (np + 1));
            defer self.allocator.free(vals);
            const thv = struct {
                fn at(t0: f64, dt: f64, k: usize, n: usize) f64 {
                    return t0 + dt * @as(f64, @floatFromInt(k)) / @as(f64, @floatFromInt(n));
                }
            };
            for (0..nt + 1) |ia| {
                for (0..np + 1) |ib| {
                    vals[ia * (np + 1) + ib] = self.torusT(tor, thv.at(arc.t0, dtheta, ia, nt), thv.at(cut_lo, cut_hi - cut_lo, ib, np));
                }
            }
            var acc: TorusAcc = .{};
            for (0..nt) |ia| {
                for (0..np) |ib| {
                    const P = struct { th: f64, ps: f64, t: f64 };
                    const q00: P = .{ .th = thv.at(arc.t0, dtheta, ia, nt), .ps = thv.at(cut_lo, cut_hi - cut_lo, ib, np), .t = vals[ia * (np + 1) + ib] };
                    const q10: P = .{ .th = thv.at(arc.t0, dtheta, ia + 1, nt), .ps = q00.ps, .t = vals[(ia + 1) * (np + 1) + ib] };
                    const q01: P = .{ .th = q00.th, .ps = thv.at(cut_lo, cut_hi - cut_lo, ib + 1, np), .t = vals[ia * (np + 1) + ib + 1] };
                    const q11: P = .{ .th = q10.th, .ps = q01.ps, .t = vals[(ia + 1) * (np + 1) + ib + 1] };
                    self.torusTri(tor, .{ .{ q00.th, q00.ps, q00.t }, .{ q10.th, q10.ps, q10.t }, .{ q11.th, q11.ps, q11.t } }, 0, &acc);
                    self.torusTri(tor, .{ .{ q00.th, q00.ps, q00.t }, .{ q11.th, q11.ps, q11.t }, .{ q01.th, q01.ps, q01.t } }, 0, &acc);
                }
            }
            out.area += acc.area;
            out.vol += acc.vol;
            out.atom_i += acc.atom_i;
            out.atom_j += acc.atom_j;
        }
        return out;
    }

    const TorusAcc = struct { area: f64 = 0, vol: f64 = 0, atom_i: f64 = 0, atom_j: f64 = 0 };
    const ReentrantAcc = struct { area: f64 = 0, vol: f64 = 0, atoms: [3]f64 = .{ 0, 0, 0 } };

    fn onArc(self: *const Ctx, c: Circle, theta: f64) bool {
        for (self.sk.arcs[c.arc_start .. c.arc_start + c.arc_len]) |a| {
            if (a.contains(theta)) return true;
        }
        return false;
    }

    fn torusT(self: *const Ctx, tor: Torus, th: f64, ps: f64) f64 {
        const opp: ?Vec3 = if (self.onArc(tor.c, th + pi)) tor.c.point(th + pi) else null;
        return self.tStar(tor.c.point(th), tor.dir(th, ps), opp, 2.0 * self.sk.probe);
    }

    /// A triangle of the (theta, psi) parameter domain with vertex values
    /// (theta, psi, t_u). Refined where t_u - p changes sign; at a leaf the
    /// kept area is the part where the linear interpolation of t_u - p is
    /// non-negative, weighted by the area element at its centroid, and the
    /// volume is the vertex average of the shell integral.
    fn torusTri(self: *Ctx, tor: Torus, q: [3][3]f64, depth: u8, acc: *TorusAcc) void {
        const p = self.sk.probe;
        const rho = tor.c.rho;
        var n_pos: u32 = 0;
        for (q) |x| n_pos += @intFromBool(x[2] >= p);
        if (n_pos != 0 and n_pos != 3 and depth < self.options.refine) {
            var m: [3][3]f64 = undefined;
            for (0..3) |k| {
                const k2 = (k + 1) % 3;
                const th = 0.5 * (q[k][0] + q[k2][0]);
                const ps = 0.5 * (q[k][1] + q[k2][1]);
                m[k] = .{ th, ps, self.torusT(tor, th, ps) };
            }
            self.torusTri(tor, .{ q[0], m[0], m[2] }, depth + 1, acc);
            self.torusTri(tor, .{ m[0], q[1], m[1] }, depth + 1, acc);
            self.torusTri(tor, .{ m[2], m[1], q[2] }, depth + 1, acc);
            self.torusTri(tor, .{ m[0], m[1], m[2] }, depth + 1, acc);
            return;
        }
        const pa = 0.5 * @abs((q[1][0] - q[0][0]) * (q[2][1] - q[0][1]) - (q[2][0] - q[0][0]) * (q[1][1] - q[0][1]));
        // Degree-2 rule at interior points; t_u interpolated linearly, the
        // shell integrand evaluated exactly in psi.
        var v: f64 = 0.0;
        for (quad2) |bc| {
            const ps = bc[0] * q[0][1] + bc[1] * q[1][1] + bc[2] * q[2][1];
            const tt = bc[0] * q[0][2] + bc[1] * q[1][2] + bc[2] * q[2][2];
            v += torusShell(rho, @min(tt, p), ps);
        }
        acc.vol += pa * v / 3.0;
        const clip = clipLinear(.{ q[0][2] - p, q[1][2] - p, q[2][2] - p });
        if (clip.frac == 0.0) return;
        const th = clip.bary[0] * q[0][0] + clip.bary[1] * q[1][0] + clip.bary[2] * q[2][0];
        const ps = clip.bary[0] * q[0][1] + clip.bary[1] * q[1][1] + clip.bary[2] * q[2][1];
        const da = pa * clip.frac * p * @abs(rho - p * @cos(ps));
        acc.area += da;
        if (self.options.per_atom) {
            const x = geom.axpy(tor.c.point(th), p, tor.dir(th, ps));
            if (self.nearestSlot(x, &.{ tor.c.i, tor.c.j }) == 0) acc.atom_i += da else acc.atom_j += da;
        }
    }

    fn splitPsi(self: *const Ctx, tor: Torus) f64 {
        const sk = self.sk;
        const p = sk.probe;
        const c = tor.c;
        const ai = sk.centers[c.i];
        const aj = sk.centers[c.j];
        const G = struct {
            fn g(s: *const Ctx, t: Torus, q: f64, a_i: Vec3, a_j: Vec3, pp: f64) f64 {
                const x = geom.axpy(t.c.point(0.0), pp, t.dir(0.0, q));
                return (geom.dist(x, a_i) - s.sk.radii[t.c.i]) - (geom.dist(x, a_j) - s.sk.radii[t.c.j]);
            }
        };
        var lo = tor.psi_i;
        var hi = tor.psi_j;
        var it: u32 = 0;
        while (it < 60) : (it += 1) {
            const mid = 0.5 * (lo + hi);
            if (G.g(self, tor, mid, ai, aj, p) < 0.0) lo = mid else hi = mid;
        }
        return 0.5 * (lo + hi);
    }

    // ------------------------------------------------------------ reentrant

    fn reentrant(self: *Ctx, vi: u32) Allocator.Error!VertexOut {
        const sk = self.sk;
        const p = sk.probe;
        const vx = sk.vertices[vi];
        var tri: [3]Vec3 = undefined;
        for (vx.balls, 0..) |b, k| tri[k] = geom.normalize(geom.sub(sk.centers[b], vx.pos));
        const clean = self.options.naive or (!self.options.force_trim and capInTetra(sk, vi, tri));
        var out: VertexOut = .{ .trimmed = !clean };
        const omega = geom.solidAngle(tri[0], tri[1], tri[2]);
        if (clean) {
            out.area = omega * p * p;
            if (self.options.per_atom) self.splitReentrant(vx.pos, tri, vx.balls, 3, &out.atoms);
            out.vol = omega * p * p * p / 3.0;
            return out;
        }
        // A grid of directions with about `cell` spacing on the probe
        // sphere, values shared between triangles; triangles that the
        // trimming curve crosses are refined.
        var max_ang: f64 = 0.0;
        for (0..3) |k| max_ang = @max(max_ang, angle(tri[k], tri[(k + 1) % 3]));
        const n: usize = @max(1, @as(usize, @intFromFloat(@ceil(p * max_ang / self.options.cell))));
        // Nearby vertices give closed-form bounds on t*; the field confirms.
        try self.gatherLocal(vx.pos, 2.0 * p);
        try self.fld.gather(self.allocator, vx.pos, 2.0 * p, 2.0 * p, &self.near);
        const cnt = (n + 1) * (n + 2) / 2;
        const dirs = try self.allocator.alloc(Vec3, cnt);
        defer self.allocator.free(dirs);
        const tval = try self.allocator.alloc(f64, cnt);
        defer self.allocator.free(tval);
        const rows = try self.allocator.alloc(usize, n + 2);
        defer self.allocator.free(rows);
        rows[0] = 0;
        for (0..n + 1) |i| rows[i + 1] = rows[i] + (n + 1 - i);
        const fn_ = @as(f64, @floatFromInt(n));
        for (0..n + 1) |i| {
            for (0..n + 1 - i) |j| {
                const a_ = @as(f64, @floatFromInt(i)) / fn_;
                const b_ = @as(f64, @floatFromInt(j)) / fn_;
                const d = geom.normalize(geom.add(geom.add(geom.scale(tri[0], 1.0 - a_ - b_), geom.scale(tri[1], a_)), geom.scale(tri[2], b_)));
                dirs[rows[i] + j] = d;
                tval[rows[i] + j] = self.tStar(vx.pos, d, null, 2.0 * p);
            }
        }
        var acc: ReentrantAcc = .{};
        for (0..n) |i| {
            for (0..n - i) |j| {
                const A = rows[i] + j;
                const B = rows[i + 1] + j;
                const C = rows[i] + j + 1;
                self.sphTriV(vx.pos, .{ dirs[A], dirs[B], dirs[C] }, .{ tval[A], tval[B], tval[C] }, vx.balls, 0, &acc);
                if (j + 1 < n - i) {
                    const D = rows[i + 1] + j + 1;
                    self.sphTriV(vx.pos, .{ dirs[B], dirs[D], dirs[C] }, .{ tval[B], tval[D], tval[C] }, vx.balls, 0, &acc);
                }
            }
        }
        out.area = acc.area;
        out.vol = acc.vol;
        out.atoms = acc.atoms;
        return out;
    }

    /// A spherical triangle of directions at v with known t_u values;
    /// refined where t_u - p changes sign.
    fn sphTriV(self: *Ctx, v: Vec3, t: [3]Vec3, tv: [3]f64, balls: [3]u32, depth: u8, acc: *ReentrantAcc) void {
        const p = self.sk.probe;
        var n_pos: u32 = 0;
        for (tv) |x| n_pos += @intFromBool(x >= p);
        if (n_pos != 0 and n_pos != 3 and depth < self.options.refine) {
            const m01 = geom.normalize(geom.add(t[0], t[1]));
            const m12 = geom.normalize(geom.add(t[1], t[2]));
            const m20 = geom.normalize(geom.add(t[2], t[0]));
            const cap = 2.0 * p;
            const v01 = self.tStar(v, m01, null, cap);
            const v12 = self.tStar(v, m12, null, cap);
            const v20 = self.tStar(v, m20, null, cap);
            self.sphTriV(v, .{ t[0], m01, m20 }, .{ tv[0], v01, v20 }, balls, depth + 1, acc);
            self.sphTriV(v, .{ m01, t[1], m12 }, .{ v01, tv[1], v12 }, balls, depth + 1, acc);
            self.sphTriV(v, .{ m20, m12, t[2] }, .{ v20, v12, tv[2] }, balls, depth + 1, acc);
            self.sphTriV(v, .{ m01, m12, m20 }, .{ v01, v12, v20 }, balls, depth + 1, acc);
            return;
        }
        const om = geom.solidAngle(t[0], t[1], t[2]);
        var cube: f64 = 0.0;
        for (quad2) |bc| {
            const xc = @min(bc[0] * tv[0] + bc[1] * tv[1] + bc[2] * tv[2], p);
            cube += xc * xc * xc / 3.0;
        }
        acc.vol += om * cube / 3.0;
        const clip = clipLinear(.{ tv[0] - p, tv[1] - p, tv[2] - p });
        if (clip.frac == 0.0) return;
        const da = om * p * p * clip.frac;
        acc.area += da;
        if (self.options.per_atom) {
            const dir = geom.normalize(geom.add(geom.add(geom.scale(t[0], clip.bary[0]), geom.scale(t[1], clip.bary[1])), geom.scale(t[2], clip.bary[2])));
            acc.atoms[self.nearestSlot(geom.axpy(v, p, dir), &balls)] += da;
        }
    }

    /// Per-atom split of an untrimmed reentrant patch: subdivide the
    /// spherical triangle `depth_left` times and give each piece to the atom
    /// whose surface is nearest its centre.
    fn splitReentrant(self: *Ctx, v: Vec3, t: [3]Vec3, balls: [3]u32, depth_left: u8, atoms: *[3]f64) void {
        if (depth_left > 0) {
            const m01 = geom.normalize(geom.add(t[0], t[1]));
            const m12 = geom.normalize(geom.add(t[1], t[2]));
            const m20 = geom.normalize(geom.add(t[2], t[0]));
            self.splitReentrant(v, .{ t[0], m01, m20 }, balls, depth_left - 1, atoms);
            self.splitReentrant(v, .{ m01, t[1], m12 }, balls, depth_left - 1, atoms);
            self.splitReentrant(v, .{ m20, m12, t[2] }, balls, depth_left - 1, atoms);
            self.splitReentrant(v, .{ m01, m12, m20 }, balls, depth_left - 1, atoms);
            return;
        }
        const p = self.sk.probe;
        const cen = geom.normalize(geom.add(geom.add(t[0], t[1]), t[2]));
        atoms[self.nearestSlot(geom.axpy(v, p, cen), &balls)] += geom.solidAngle(t[0], t[1], t[2]) * p * p;
    }
};

/// Certificate that the reentrant patch of vertex vi is not trimmed: the
/// cap `v + p w`, `w` in the cone of the three contact directions, stays
/// in the tetrahedron of v and the three atom centres, so no admissible
/// probe centre is nearer to it than v
/// (`proofs/ZsurfProofs/Reentrant.lean`). With n the unit normal of the
/// centres' plane pointing to v at height h, that is
/// `p max_w <w, -n> <= h`.
fn capInTetra(sk: *const Skeleton, vi: u32, tri: [3]Vec3) bool {
    const vx = sk.vertices[vi];
    const a0 = sk.centers[vx.balls[0]];
    const nn = geom.cross(geom.sub(sk.centers[vx.balls[1]], a0), geom.sub(sk.centers[vx.balls[2]], a0));
    const nl = geom.norm(nn);
    if (nl == 0.0) return false;
    var n = geom.scale(nn, 1.0 / nl);
    var h = geom.dot(geom.sub(vx.pos, a0), n);
    if (h < 0.0) {
        n = geom.scale(n, -1.0);
        h = -h;
    }
    const g = geom.scale(n, -1.0);
    const max_cos = geom.dot(nearestConeDir(g, tri), g);
    return sk.probe * max_cos <= h - sk.tol();
}

const Clip = struct {
    /// Fraction of the triangle where the linear interpolant is >= 0.
    frac: f64,
    /// Barycentric centroid of that part.
    bary: [3]f64,
};

/// Part of a triangle where the linear function with vertex values g is
/// non-negative: its area fraction and barycentric centroid.
fn clipLinear(g: [3]f64) Clip {
    var n_pos: u32 = 0;
    for (g) |x| n_pos += @intFromBool(x >= 0.0);
    const third = 1.0 / 3.0;
    if (n_pos == 3) return .{ .frac = 1.0, .bary = .{ third, third, third } };
    if (n_pos == 0) return .{ .frac = 0.0, .bary = .{ third, third, third } };
    // The lone vertex k has the minority sign.
    const lone_pos = n_pos == 1;
    var k: usize = 0;
    for (0..3) |i| {
        if ((g[i] >= 0.0) == lone_pos) k = i;
    }
    const a = (k + 1) % 3;
    const b = (k + 2) % 3;
    const sa = g[k] / (g[k] - g[a]);
    const sb = g[k] / (g[k] - g[b]);
    const small = sa * sb;
    // Centroid of the corner triangle (k, k + sa (a - k), k + sb (b - k)).
    var cs: [3]f64 = .{ 0, 0, 0 };
    cs[k] = (1.0 + (1.0 - sa) + (1.0 - sb)) / 3.0;
    cs[a] = sa / 3.0;
    cs[b] = sb / 3.0;
    if (lone_pos) return .{ .frac = small, .bary = cs };
    const rest = 1.0 - small;
    var cr: [3]f64 = undefined;
    for (0..3) |i| cr[i] = (third - small * cs[i]) / rest;
    return .{ .frac = rest, .bary = cr };
}

fn nearestConeDir(u: Vec3, t: [3]Vec3) Vec3 {
    if (angDistToTriangle(u, t) == 0.0) return u;
    var best = t[0];
    var bd = std.math.inf(f64);
    for (0..3) |k| {
        const a = t[k];
        const b = t[(k + 1) % 3];
        const nn = geom.cross(a, b);
        const nl = geom.norm(nn);
        var cand: [3]Vec3 = .{ a, b, a };
        var nc: usize = 2;
        if (nl > 1e-14) {
            const nrm = geom.scale(nn, 1.0 / nl);
            const up = geom.axpy(u, -geom.dot(u, nrm), nrm);
            if (geom.norm(up) > 1e-14 and geom.dot(geom.cross(a, up), nrm) >= 0.0 and geom.dot(geom.cross(up, b), nrm) >= 0.0) {
                cand[2] = geom.normalize(up);
                nc = 3;
            }
        }
        for (cand[0..nc]) |c| {
            const ang = angle(u, c);
            if (ang < bd) {
                bd = ang;
                best = c;
            }
        }
    }
    return best;
}

const testing = std.testing;

fn expectRel(expected: f64, actual: f64, rel: f64) !void {
    try testing.expectApproxEqAbs(expected, actual, rel * @abs(expected));
}

test "one atom: SES is the atom sphere" {
    const c = [_]Vec3{.{ 1, 2, 3 }};
    const r = [_]f64{1.7};
    var res = try compute(testing.allocator, &c, &r, 1.4, .{});
    defer res.deinit(testing.allocator);
    try expectRel(4.0 * pi * 1.7 * 1.7, res.area, 1e-7);
    try expectRel(4.0 / 3.0 * pi * 1.7 * 1.7 * 1.7, res.volume, 1e-7);
    try expectRel(res.area, res.atom_area[0], 1e-12);
}

test "two far atoms: two spheres" {
    const c = [_]Vec3{ .{ 0, 0, 0 }, .{ 10, 0, 0 } };
    const r = [_]f64{ 1.5, 1.2 };
    var res = try compute(testing.allocator, &c, &r, 1.4, .{});
    defer res.deinit(testing.allocator);
    try expectRel(4.0 * pi * (1.5 * 1.5 + 1.2 * 1.2), res.area, 1e-7);
}

test "two touching atoms: closed form torus" {
    // Two equal atoms, gap smaller than the probe: one full torus ring.
    const r: f64 = 1.5;
    const p: f64 = 1.0;
    const d: f64 = 3.4;
    const c = [_]Vec3{ .{ 0, 0, 0 }, .{ d, 0, 0 } };
    const rr = [_]f64{ r, r };
    var res = try compute(testing.allocator, &c, &rr, p, .{});
    defer res.deinit(testing.allocator);
    // Closed form: caps of each atom outside the cone to the probe circle,
    // plus the torus between.
    const big = r + p;
    const h = d / 2.0;
    const rho = @sqrt(big * big - h * h);
    const psi = std.math.atan2(h, rho); // half-angle of the wedge
    const torus = 2.0 * pi * p * (rho * 2.0 * psi - p * 2.0 * @sin(psi));
    // Each atom keeps the part of its sphere beyond the contact circle:
    // cap height r * (1 + h / big).
    const caps = 2.0 * (2.0 * pi * r * r * (1.0 + h / big));
    try expectRel(caps + torus, res.area, 1e-7);
    try testing.expectEqual(@as(u32, 0), res.counts.trimmed_arcs);
}

test "torus certificate: p cos(psi) <= rho is the triangle of proofs/ZsurfProofs/Torus.lean" {
    // For x = c + p dir(theta, psi) with psi between the contact angles, the
    // barycentric weight of c in the triangle (a_i, a_j, c) is >= 0 exactly
    // when p cos(psi) <= rho (and the weights of a_i, a_j are >= 0).
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(7);
    const rnd = prng.random();
    for (0..50) |_| {
        const r0 = 1.0 + rnd.float(f64);
        const r1 = 1.0 + rnd.float(f64);
        const p = 0.5 + 1.5 * rnd.float(f64);
        const d = 0.3 + (r0 + r1 + 2.0 * p - 0.3) * rnd.float(f64);
        const centers = [_]Vec3{ .{ 0, 0, 0 }, .{ d, 0, 0 } };
        const radii = [_]f64{ r0, r1 };
        var sk = try skeleton.build(allocator, &centers, &radii, p);
        defer sk.deinit(allocator);
        for (sk.circles) |c| {
            const tor = Torus.of(&sk, c);
            const theta = 2.0 * pi * rnd.float(f64);
            const o = c.point(theta);
            const A = geom.sub(sk.centers[c.i], o);
            const B = geom.sub(sk.centers[c.j], o);
            for (0..20) |k| {
                const psi = tor.lo + (tor.hi - tor.lo) * @as(f64, @floatFromInt(k)) / 19.0;
                const X = geom.scale(tor.dir(theta, psi), p);
                // Solve X = alpha A + beta B (X is in the plane of A and B).
                const aa = geom.dot(A, A);
                const ab = geom.dot(A, B);
                const bb = geom.dot(B, B);
                const det = aa * bb - ab * ab;
                const alpha = (geom.dot(X, A) * bb - geom.dot(X, B) * ab) / det;
                const beta = (geom.dot(X, B) * aa - geom.dot(X, A) * ab) / det;
                const resid = geom.norm(geom.sub(X, geom.add(geom.scale(A, alpha), geom.scale(B, beta))));
                try std.testing.expect(resid < 1e-9);
                try std.testing.expect(alpha > -1e-9 and beta > -1e-9);
                const gamma = 1.0 - alpha - beta;
                const radial = c.rho - p * @cos(psi);
                if (@abs(radial) > 1e-9) try std.testing.expectEqual(radial > 0.0, gamma > 0.0);
            }
        }
    }
}

test "reentrant certificate: capInTetra keeps the cap in the tetrahedron of proofs/ZsurfProofs/Reentrant.lean" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(11);
    const rnd = prng.random();
    var n_clean: usize = 0;
    var n_flag: usize = 0;
    for (0..200) |_| {
        const p = 0.5 + 1.5 * rnd.float(f64);
        var centers: [3]Vec3 = undefined;
        var radii: [3]f64 = undefined;
        for (0..3) |k| {
            radii[k] = 1.0 + rnd.float(f64);
            for (0..3) |m| centers[k][m] = 4.0 * rnd.float(f64);
        }
        var sk = try skeleton.build(allocator, &centers, &radii, p);
        defer sk.deinit(allocator);
        for (sk.vertices, 0..) |vx, vi| {
            var tri: [3]Vec3 = undefined;
            for (vx.balls, 0..) |b, k| tri[k] = geom.normalize(geom.sub(sk.centers[b], vx.pos));
            const clean = capInTetra(&sk, @intCast(vi), tri);
            if (clean) n_clean += 1 else n_flag += 1;
            // Barycentric weight of v for x = v + p w: x - v = sum l_k (a_k - v).
            const E = [3]Vec3{ geom.sub(sk.centers[vx.balls[0]], vx.pos), geom.sub(sk.centers[vx.balls[1]], vx.pos), geom.sub(sk.centers[vx.balls[2]], vx.pos) };
            const det = geom.dot(E[0], geom.cross(E[1], E[2]));
            var min_gamma: f64 = std.math.inf(f64);
            for (0..400) |_| {
                var wts: [3]f64 = undefined;
                for (&wts) |*x| x.* = rnd.float(f64);
                const w = geom.normalize(geom.add(geom.add(geom.scale(tri[0], wts[0]), geom.scale(tri[1], wts[1])), geom.scale(tri[2], wts[2])));
                const X = geom.scale(w, p);
                const l0 = geom.dot(X, geom.cross(E[1], E[2])) / det;
                const l1 = geom.dot(E[0], geom.cross(X, E[2])) / det;
                const l2 = geom.dot(E[0], geom.cross(E[1], X)) / det;
                try std.testing.expect(l0 > -1e-9 and l1 > -1e-9 and l2 > -1e-9);
                min_gamma = @min(min_gamma, 1.0 - l0 - l1 - l2);
            }
            if (clean) try std.testing.expect(min_gamma > -1e-9);
        }
    }
    try std.testing.expect(n_clean > 0 and n_flag > 0);
}

test "multithreaded patch evaluation is bit-for-bit identical to single-threaded" {
    const allocator = std.testing.allocator;
    var prng = std.Random.DefaultPrng.init(19);
    const rnd = prng.random();
    var centers: [24]Vec3 = undefined;
    var radii: [24]f64 = undefined;
    for (0..centers.len) |i| {
        radii[i] = 1.2 + 0.8 * rnd.float(f64);
        centers[i] = .{ 6.0 * rnd.float(f64), 6.0 * rnd.float(f64), 6.0 * rnd.float(f64) };
    }
    for ([_]bool{ false, true }) |force_trim| {
        var r1 = try compute(allocator, &centers, &radii, 1.4, .{ .force_trim = force_trim, .threads = 1 });
        defer r1.deinit(allocator);
        var r4 = try compute(allocator, &centers, &radii, 1.4, .{ .force_trim = force_trim, .threads = 4 });
        defer r4.deinit(allocator);

        try testing.expectEqual(@as(u64, @bitCast(r1.area)), @as(u64, @bitCast(r4.area)));
        try testing.expectEqual(@as(u64, @bitCast(r1.volume)), @as(u64, @bitCast(r4.volume)));
        try testing.expectEqual(@as(u64, @bitCast(r1.toroidal_area)), @as(u64, @bitCast(r4.toroidal_area)));
        try testing.expectEqual(@as(u64, @bitCast(r1.reentrant_area)), @as(u64, @bitCast(r4.reentrant_area)));
        try testing.expectEqual(r1.counts, r4.counts);
        for (r1.atom_area, r4.atom_area) |a, b| {
            try testing.expectEqual(@as(u64, @bitCast(a)), @as(u64, @bitCast(b)));
        }
    }
}
