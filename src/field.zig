//! Exact distance from a point to the free set `F` (probe centres that do
//! not enter any atom), the complement of the open SAS balls.
//!
//! For x inside the union of SAS balls, the nearest point of `F` lies on
//! its boundary: in the interior of an exposed sphere patch (then it is the
//! radial projection of x onto that sphere), in the interior of an exposed
//! arc (then it is the point of that circle nearest to x), or at a vertex.
//! So the distance is the minimum over those candidates that are actually
//! in `F`. Outside the union the distance is 0.

const std = @import("std");
const Allocator = std.mem.Allocator;
const geom = @import("geom.zig");
const Vec3 = geom.Vec3;
const skeleton = @import("skeleton.zig");
const Skeleton = skeleton.Skeleton;

pub const Field = struct {
    sk: *const Skeleton,
    atoms: geom.Grid,
    circles: geom.Grid,
    vertices: geom.Grid,
    max_rho: f64,

    pub fn init(allocator: Allocator, sk: *const Skeleton) Allocator.Error!Field {
        const cell = @max(sk.max_big, 1e-3);
        var atoms = try geom.Grid.init(allocator, sk.centers, cell);
        errdefer atoms.deinit(allocator);
        const co = try allocator.alloc(Vec3, sk.circles.len);
        defer allocator.free(co);
        var max_rho: f64 = 0.0;
        for (sk.circles, co) |c, *o| {
            o.* = c.o;
            max_rho = @max(max_rho, c.rho);
        }
        var circles = try geom.Grid.init(allocator, co, cell);
        errdefer circles.deinit(allocator);
        const vp = try allocator.alloc(Vec3, sk.vertices.len);
        defer allocator.free(vp);
        for (sk.vertices, vp) |v, *p| p.* = v.pos;
        const vertices = try geom.Grid.init(allocator, vp, @max(sk.probe, 1e-3));
        return .{ .sk = sk, .atoms = atoms, .circles = circles, .vertices = vertices, .max_rho = max_rho };
    }

    pub fn deinit(self: *Field, allocator: Allocator) void {
        self.atoms.deinit(allocator);
        self.circles.deinit(allocator);
        self.vertices.deinit(allocator);
        self.* = undefined;
    }

    /// Whether x is inside some open SAS ball.
    pub fn inUnion(self: *const Field, x: Vec3) bool {
        const Ctx = struct {
            f: *const Field,
            x: Vec3,
            hit: bool = false,
            fn visit(c: *@This(), k: u32) void {
                if (c.hit) return;
                const r = c.f.sk.big[k];
                if (geom.dist2(c.x, c.f.sk.centers[k]) < r * r) c.hit = true;
            }
        };
        var ctx: Ctx = .{ .f = self, .x = x };
        self.atoms.query(x, self.sk.max_big, &ctx, Ctx.visit);
        return ctx.hit;
    }

    /// `min(dist(x, F), cap)`: the exact distance when it is below `cap`.
    /// Points outside the union get 0.
    pub fn distanceCapped(self: *const Field, x: Vec3, cap: f64) f64 {
        return self.distanceIn(x, cap, null);
    }

    /// The features near a region, for repeated evaluations there.
    pub const Local = struct {
        atoms: std.ArrayList(u32) = .empty,
        circles: std.ArrayList(u32) = .empty,
        vertices: std.ArrayList(u32) = .empty,

        pub fn deinit(self: *Local, allocator: Allocator) void {
            self.atoms.deinit(allocator);
            self.circles.deinit(allocator);
            self.vertices.deinit(allocator);
        }
    };

    /// Collect into `local` every feature that `distanceIn` may need for
    /// points x within `radius` of `center` and caps up to `cap`.
    pub fn gather(self: *const Field, allocator: Allocator, center: Vec3, radius: f64, cap: f64, local: *Local) Allocator.Error!void {
        local.atoms.clearRetainingCapacity();
        local.circles.clearRetainingCapacity();
        local.vertices.clearRetainingCapacity();
        const sk = self.sk;
        var tmp: std.ArrayList(u32) = .empty;
        defer tmp.deinit(allocator);
        // Atoms: inUnion needs balls containing x; the sphere candidates
        // need spheres within cap of x.
        try self.atoms.collect(allocator, center, radius + cap + sk.max_big, &tmp);
        for (tmp.items) |l| {
            if (geom.dist(center, sk.centers[l]) < radius + cap + sk.big[l]) try local.atoms.append(allocator, l);
        }
        tmp.clearRetainingCapacity();
        try self.circles.collect(allocator, center, radius + cap + self.max_rho, &tmp);
        for (tmp.items) |ci| {
            if (geom.dist(center, sk.circles[ci].o) < radius + cap + sk.circles[ci].rho) try local.circles.append(allocator, ci);
        }
        tmp.clearRetainingCapacity();
        try self.vertices.collect(allocator, center, radius + cap, &tmp);
        for (tmp.items) |vi| {
            if (geom.dist(center, sk.vertices[vi].pos) < radius + cap) try local.vertices.append(allocator, vi);
        }
    }

    /// `distanceCapped`, scanning only the features in `local` when given
    /// (which must come from `gather` for a region containing x and a cap
    /// at least `cap`).
    pub fn distanceIn(self: *const Field, x: Vec3, cap: f64, local: ?*const Local) f64 {
        if (local) |loc| {
            var inside = false;
            for (loc.atoms.items) |k| {
                const r = self.sk.big[k];
                if (geom.dist2(x, self.sk.centers[k]) < r * r) {
                    inside = true;
                    break;
                }
            }
            if (!inside) return 0.0;
        } else if (!self.inUnion(x)) return 0.0;
        const Ctx = struct {
            f: *const Field,
            x: Vec3,
            best: f64,

            fn sphere(c: *@This(), l: u32) void {
                const sk = c.f.sk;
                if (sk.nested[l]) return;
                const a = sk.centers[l];
                const w = geom.sub(c.x, a);
                const dw = geom.norm(w);
                const dd = @abs(dw - sk.big[l]);
                if (dd >= c.best or dw == 0.0) return;
                const q = geom.axpy(a, sk.big[l] / dw, w);
                if (sk.isFree(q, l, &.{l})) c.best = dd;
            }

            fn circle(c: *@This(), ci: u32) void {
                const sk = c.f.sk;
                const cr = sk.circles[ci];
                const w = geom.sub(c.x, cr.o);
                const z = geom.dot(w, cr.e);
                const wu = geom.dot(w, cr.u);
                const wv = geom.dot(w, cr.v);
                const rp = @sqrt(wu * wu + wv * wv);
                const dd = @sqrt(z * z + (rp - cr.rho) * (rp - cr.rho));
                if (dd >= c.best) return;
                if (rp <= 1e-12 * sk.scale) {
                    // Every point of the circle is at this distance; the
                    // circle has at least one exposed arc.
                    c.best = dd;
                    return;
                }
                const theta = std.math.atan2(wv, wu);
                for (sk.arcs[cr.arc_start .. cr.arc_start + cr.arc_len]) |arc| {
                    if (arc.contains(theta)) {
                        c.best = dd;
                        return;
                    }
                }
            }

            fn vertex(c: *@This(), vi: u32) void {
                const dd = geom.dist(c.x, c.f.sk.vertices[vi].pos);
                if (dd < c.best) c.best = dd;
            }
        };
        var ctx: Ctx = .{ .f = self, .x = x, .best = cap };
        if (local) |loc| {
            for (loc.vertices.items) |vi| Ctx.vertex(&ctx, vi);
            for (loc.circles.items) |ci| Ctx.circle(&ctx, ci);
            for (loc.atoms.items) |l| Ctx.sphere(&ctx, l);
            return ctx.best;
        }
        self.vertices.query(x, cap, &ctx, Ctx.vertex);
        self.circles.query(x, cap + self.max_rho, &ctx, Ctx.circle);
        self.atoms.query(x, cap + self.sk.max_big, &ctx, Ctx.sphere);
        return ctx.best;
    }
};

const testing = std.testing;

test "one ball: distance to F is R - |x - a| inside" {
    const c = [_]Vec3{.{ 0, 0, 0 }};
    const r = [_]f64{1.5};
    var sk = try skeleton.build(testing.allocator, &c, &r, 1.0);
    defer sk.deinit(testing.allocator);
    var f = try Field.init(testing.allocator, &sk);
    defer f.deinit(testing.allocator);
    try testing.expectApproxEqAbs(@as(f64, 1.5), f.distanceCapped(.{ 1.0, 0, 0 }, 10.0), 1e-12);
    try testing.expectEqual(@as(f64, 0.0), f.distanceCapped(.{ 3.0, 0, 0 }, 10.0));
    try testing.expectApproxEqAbs(@as(f64, 0.5), f.distanceCapped(.{ 1.0, 0, 0 }, 0.5), 1e-12);
}

test "two balls: a point on the axis between them is nearest to the circle" {
    const c = [_]Vec3{ .{ 0, 0, 0 }, .{ 3, 0, 0 } };
    const r = [_]f64{ 1.5, 1.5 };
    var sk = try skeleton.build(testing.allocator, &c, &r, 1.0);
    defer sk.deinit(testing.allocator);
    var f = try Field.init(testing.allocator, &sk);
    defer f.deinit(testing.allocator);
    // Circle at x = 1.5 with radius sqrt(2.5^2 - 1.5^2) = 2.
    try testing.expectApproxEqAbs(@as(f64, 2.0), f.distanceCapped(.{ 1.5, 0, 0 }, 10.0), 1e-12);
    // Near ball 0's far side the sphere is nearer.
    try testing.expectApproxEqAbs(@as(f64, 0.5), f.distanceCapped(.{ -2.0, 0, 0 }, 10.0), 1e-12);
}
