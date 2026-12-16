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
//! overlaps, spindle tori). A conservative certificate decides which arcs and
//! vertices can be trimmed: the others use closed forms, the trimmed ones are
//! integrated numerically with the exact `t*` from `field.Field`.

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
};

pub const Counts = struct {
    arcs: u32 = 0,
    vertices: u32 = 0,
    trimmed_arcs: u32 = 0,
    trimmed_vertices: u32 = 0,
    spindle_arcs: u32 = 0,
    /// Which certificate test failed first (diagnostics).
    fail: [6]u32 = @splat(0),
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

    var ctx: Ctx = .{ .allocator = allocator, .sk = &sk, .fld = &fld, .options = options, .res = &res, .exposed = sas.atom_area };
    defer ctx.scratch.deinit(allocator);
    defer ctx.scratch2.deinit(allocator);
    defer ctx.local.deinit(allocator);
    defer ctx.near.deinit(allocator);

    for (sk.arcs) |arc| shell += try ctx.torus(arc);
    for (sk.vertices, 0..) |_, vi| shell += try ctx.reentrant(@intCast(vi));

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

/// Exact distance from P to an arc.
fn arcDist(sk: *const Skeleton, arc: Arc, P: Vec3) f64 {
    const c = sk.circles[arc.circle];
    const w = geom.sub(P, c.o);
    const z = geom.dot(w, c.e);
    const wu = geom.dot(w, c.u);
    const wv = geom.dot(w, c.v);
    const rp = @sqrt(wu * wu + wv * wv);
    if (rp <= 1e-12 * sk.scale) return @sqrt(z * z + c.rho * c.rho);
    if (arc.contains(std.math.atan2(wv, wu))) return @sqrt(z * z + (rp - c.rho) * (rp - c.rho));
    return @min(geom.dist(P, c.point(arc.t0)), geom.dist(P, c.point(arc.t1)));
}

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

/// Distance from P to the cone sector {v + t w : 0 <= t <= p, w in tri}.
fn coneDist(v: Vec3, tri: [3]Vec3, p: f64, P: Vec3) f64 {
    const q = geom.sub(P, v);
    const D = geom.norm(q);
    if (D == 0.0) return 0.0;
    const alpha = angDistToTriangle(geom.scale(q, 1.0 / D), tri);
    const ca = @cos(alpha);
    if (ca <= 0.0) return D;
    if (D * ca <= p) return D * @sin(alpha);
    return @sqrt(@max(0.0, D * D + p * p - 2.0 * p * D * ca));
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

const Ctx = struct {
    allocator: Allocator,
    sk: *const Skeleton,
    fld: *const Field,
    options: Options,
    res: *Result,
    /// Exposed SAS area per ball (0: buried).
    exposed: []const f64,
    scratch: std.ArrayList(u32) = .empty,
    scratch2: std.ArrayList(u32) = .empty,
    /// Vertex positions near the patch being integrated.
    local: std.ArrayList(Vec3) = .empty,
    /// Features near the patch being integrated, for the field.
    near: Field.Local = .{},
    /// Whether points of F other than `local` (and the opposite point) may
    /// bound t*; if not, the closed-form bound is exact.
    confirm: bool = true,

    fn failed(self: *Ctx, k: usize) bool {
        self.res.counts.fail[k] += 1;
        return false;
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
        if (!self.confirm) return t;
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

    fn nearestAtom(self: *const Ctx, x: Vec3, atoms: []const u32) u32 {
        var best: u32 = atoms[0];
        var bd = std.math.inf(f64);
        for (atoms) |k| {
            const dd = geom.dist(x, self.sk.centers[k]) - self.sk.radii[k];
            if (dd < bd) {
                bd = dd;
                best = k;
            }
        }
        return best;
    }

    // ---------------------------------------------------------------- tori

    fn torus(self: *Ctx, arc: Arc) Allocator.Error!f64 {
        const sk = self.sk;
        const p = sk.probe;
        const c = sk.circles[arc.circle];
        const tor = Torus.of(sk, c);
        const dtheta = arc.t1 - arc.t0;
        const spindle = c.rho < p * tor.maxCos();
        if (spindle) self.res.counts.spindle_arcs += 1;

        if (self.options.naive or (!spindle and !self.options.force_trim)) {
            const s_lo = @sin(tor.lo);
            const s_hi = @sin(tor.hi);
            const area = p * dtheta * (c.rho * (tor.hi - tor.lo) - p * (s_hi - s_lo));
            self.res.toroidal_area += area;
            if (self.options.per_atom) {
                // Split at the angle where the surface is equally far from
                // both atom surfaces (independent of theta).
                const ps = self.splitPsi(tor);
                const a_i = p * dtheta * (c.rho * @abs(ps - tor.psi_i) - p * @abs(@sin(ps) - @sin(tor.psi_i)));
                const a_j = area - a_i;
                self.res.atom_area[c.i] += a_i;
                self.res.atom_area[c.j] += a_j;
            }
            return dtheta * (c.rho * p * p / 2.0 * (tor.hi - tor.lo) - p * p * p / 3.0 * (s_hi - s_lo));
        }

        self.res.counts.trimmed_arcs += 1;
        try self.gatherLocal(c.o, c.rho + 2.0 * p);
        try self.fld.gather(self.allocator, c.o, c.rho + 2.0 * p, 2.0 * p, &self.near);
        self.confirm = true;

        // Directions with p cos(psi) <= rho never cross the axis, and there
        // nothing of F is nearer than the circle (two-ball argument), so
        // t* = p in closed form. Only |psi| < psi_s can be trimmed.
        var vol: f64 = 0.0;
        var area: f64 = 0.0;
        const psi_s = if (c.rho >= p) 0.0 else std.math.acos(c.rho / p);
        const cut_lo = std.math.clamp(-psi_s, tor.lo, tor.hi);
        const cut_hi = std.math.clamp(psi_s, tor.lo, tor.hi);
        for ([2][2]f64{ .{ tor.lo, cut_lo }, .{ cut_hi, tor.hi } }) |r| {
            if (!(r[1] > r[0])) continue;
            const a_r = p * dtheta * (c.rho * (r[1] - r[0]) - p * (@sin(r[1]) - @sin(r[0])));
            area += a_r;
            vol += dtheta * (c.rho * p * p / 2.0 * (r[1] - r[0]) - p * p * p / 3.0 * (@sin(r[1]) - @sin(r[0])));
            if (self.options.per_atom) {
                // Assign by the nearer contact (psi_i or psi_j end).
                const mid = 0.5 * (r[0] + r[1]);
                const k = if (@abs(mid - tor.psi_i) < @abs(mid - tor.psi_j)) c.i else c.j;
                self.res.atom_area[k] += a_r;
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
            var acc: Acc = .{};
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
            area += acc.area;
            vol += acc.vol;
        }
        self.res.toroidal_area += area;
        return vol;
    }

    const Acc = struct { area: f64 = 0, vol: f64 = 0 };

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
    fn torusTri(self: *Ctx, tor: Torus, q: [3][3]f64, depth: u8, acc: *Acc) void {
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
            self.res.atom_area[self.nearestAtom(x, &.{ tor.c.i, tor.c.j })] += da;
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

    fn reentrant(self: *Ctx, vi: u32) Allocator.Error!f64 {
        const sk = self.sk;
        const p = sk.probe;
        const vx = sk.vertices[vi];
        var tri: [3]Vec3 = undefined;
        for (vx.balls, 0..) |b, k| tri[k] = geom.normalize(geom.sub(sk.centers[b], vx.pos));
        const clean = self.options.naive or (!self.options.force_trim and try self.vertexClean(vi, tri));
        if (!clean) self.res.counts.trimmed_vertices += 1;
        const omega = geom.solidAngle(tri[0], tri[1], tri[2]);
        if (clean) {
            const area = omega * p * p;
            self.res.reentrant_area += area;
            if (self.options.per_atom) self.splitReentrant(vx.pos, tri, vx.balls, 3);
            return omega * p * p * p / 3.0;
        }
        // A grid of directions with about `cell` spacing on the probe
        // sphere, values shared between triangles; triangles that the
        // trimming curve crosses are refined.
        var max_ang: f64 = 0.0;
        for (0..3) |k| max_ang = @max(max_ang, angle(tri[k], tri[(k + 1) % 3]));
        const n: usize = @max(1, @as(usize, @intFromFloat(@ceil(p * max_ang / self.options.cell))));
        // Competitors: the vertices in W in closed form; arcs or spheres in W
        // need the field.
        self.local.clearRetainingCapacity();
        self.confirm = try self.vertexCompetitors(vi, tri);
        if (self.confirm) try self.fld.gather(self.allocator, vx.pos, 2.0 * p, 2.0 * p, &self.near);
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
        var acc: Acc = .{};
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
        self.res.reentrant_area += acc.area;
        return acc.vol;
    }

    /// A spherical triangle of directions at v with known t_u values;
    /// refined where t_u - p changes sign.
    fn sphTriV(self: *Ctx, v: Vec3, t: [3]Vec3, tv: [3]f64, balls: [3]u32, depth: u8, acc: *Acc) void {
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
            self.res.atom_area[self.nearestAtom(geom.axpy(v, p, dir), &balls)] += da;
        }
    }

    /// Per-atom split of an untrimmed reentrant patch: subdivide the
    /// spherical triangle `depth_left` times and give each piece to the atom
    /// whose surface is nearest its centre.
    fn splitReentrant(self: *Ctx, v: Vec3, t: [3]Vec3, balls: [3]u32, depth_left: u8) void {
        if (depth_left > 0) {
            const m01 = geom.normalize(geom.add(t[0], t[1]));
            const m12 = geom.normalize(geom.add(t[1], t[2]));
            const m20 = geom.normalize(geom.add(t[2], t[0]));
            self.splitReentrant(v, .{ t[0], m01, m20 }, balls, depth_left - 1);
            self.splitReentrant(v, .{ m01, t[1], m12 }, balls, depth_left - 1);
            self.splitReentrant(v, .{ m20, m12, t[2] }, balls, depth_left - 1);
            self.splitReentrant(v, .{ m01, m12, m20 }, balls, depth_left - 1);
            return;
        }
        const p = self.sk.probe;
        const cen = geom.normalize(geom.add(geom.add(t[0], t[1]), t[2]));
        self.res.atom_area[self.nearestAtom(geom.axpy(v, p, cen), &balls)] += geom.solidAngle(t[0], t[1], t[2]) * p * p;
    }

    fn vertexClean(self: *Ctx, vi: u32, tri: [3]Vec3) Allocator.Error!bool {
        return (try self.scanW(vi, tri, false)) == .clean;
    }

    /// Fill `self.local` with the vertices in W; returns whether an arc or
    /// sphere patch may lie in W as well.
    fn vertexCompetitors(self: *Ctx, vi: u32, tri: [3]Vec3) Allocator.Error!bool {
        return (try self.scanW(vi, tri, true)) == .other;
    }

    const Scan = enum { clean, vertices, other };

    fn scanW(self: *Ctx, vi: u32, tri: [3]Vec3, collect: bool) Allocator.Error!Scan {
        const sk = self.sk;
        const fld = self.fld;
        const p = sk.probe;
        const vx = sk.vertices[vi];
        const v = vx.pos;
        var result: Scan = .clean;

        self.scratch.clearRetainingCapacity();
        try fld.vertices.collect(self.allocator, v, 2.0 * p, &self.scratch);
        for (self.scratch.items) |y| {
            if (y == vi) continue;
            if (inW(v, tri, p, sk.vertices[y].pos, 0.0)) {
                if (!collect) {
                    _ = self.failed(3);
                    return .vertices;
                }
                result = .vertices;
                try self.local.append(self.allocator, sk.vertices[y].pos);
            }
        }

        self.scratch.clearRetainingCapacity();
        try fld.circles.collect(self.allocator, v, 2.0 * p + fld.max_rho, &self.scratch);
        for (self.scratch.items) |ci| {
            const c2 = sk.circles[ci];
            for (sk.arcs[c2.arc_start .. c2.arc_start + c2.arc_len]) |a2| {
                if (a2.v0 == vi or a2.v1 == vi) continue;
                if (arcDist(sk, a2, v) >= 2.0 * p) continue;
                if (arcMeetsW(v, tri, p, c2, a2.t0, a2.t1, 0)) {
                    if (!collect) _ = self.failed(5);
                    return .other;
                }
            }
        }

        self.scratch.clearRetainingCapacity();
        try fld.atoms.collect(self.allocator, v, 2.0 * p + sk.max_big, &self.scratch);
        for (self.scratch.items) |l| {
            if (l == vx.balls[0] or l == vx.balls[1] or l == vx.balls[2] or sk.nested[l]) continue;
            if (self.exposed[l] == 0.0) continue;
            const al = sk.centers[l];
            const D = geom.dist(v, al);
            if (D >= 2.0 * p + sk.big[l]) continue;
            const alpha = angDistToTriangle(geom.scale(geom.sub(al, v), 1.0 / D), tri);
            // Patch point nearest a_l and its distance.
            const ca = @cos(alpha);
            const zd = @sqrt(@max(0.0, D * D + p * p - 2.0 * p * D * ca));
            if (zd >= sk.big[l] + p) continue;
            const z = geom.axpy(v, p, nearestConeDir(geom.scale(geom.sub(al, v), 1.0 / D), tri));
            const dz = geom.dist(z, al);
            if (dz == 0.0 or sk.isFree(geom.axpy(al, sk.big[l] / dz, geom.sub(z, al)), l, &.{l})) {
                if (!collect) _ = self.failed(4);
                return .other;
            }
        }
        return result;
    }
};

/// phi(q) = max_w (q - v).w - |q - v|^2 / (2p) over the cone directions w;
/// q is in W exactly when phi(q) > 0.
fn phiW(v: Vec3, tri: [3]Vec3, p: f64, q: Vec3) f64 {
    const d = geom.sub(q, v);
    const D = geom.norm(d);
    if (D == 0.0) return 0.0;
    const alpha = angDistToTriangle(geom.scale(d, 1.0 / D), tri);
    return D * @cos(alpha) - D * D / (2.0 * p);
}

/// Whether some point of the circle arc [ta, tb] may lie in W. Sound: the
/// gradient of phi is w* - (q - v) / p, of length at most 1 + |q - v| / p,
/// so over an arc piece of half-length L around q_mid, phi is at most
/// phi(q_mid) + (1 + (|q_mid - v| + L) / p) L. Pieces that cannot be
/// decided are split; past the depth limit the answer is "may".
fn arcMeetsW(v: Vec3, tri: [3]Vec3, p: f64, c: Circle, ta: f64, tb: f64, depth: u8) bool {
    const tm = 0.5 * (ta + tb);
    const q = c.point(tm);
    const f = phiW(v, tri, p, q);
    if (f > 0.0) return true;
    const L = c.rho * (tb - ta) / 2.0;
    const lip = 1.0 + (geom.dist(q, v) + L) / p;
    if (f + lip * L <= 0.0) return false;
    if (depth >= 24) return true;
    return arcMeetsW(v, tri, p, c, ta, tm, depth + 1) or arcMeetsW(v, tri, p, c, tm, tb, depth + 1);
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

/// Whether q lies in W (see `vertexClean`), with an absolute margin on
/// phi(q) = max_w (q - v).w - |q - v|^2 / (2p).
fn inW(v: Vec3, tri: [3]Vec3, p: f64, q: Vec3, margin: f64) bool {
    const d = geom.sub(q, v);
    const D = geom.norm(d);
    if (D == 0.0) return false;
    const alpha = angDistToTriangle(geom.scale(d, 1.0 / D), tri);
    return D * @cos(alpha) - D * D / (2.0 * p) > -margin;
}

/// The direction in the spherical triangle nearest to unit u.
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
