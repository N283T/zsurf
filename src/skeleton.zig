//! The solvent accessible skeleton: the circles where two SAS spheres meet,
//! the arcs of those circles on the boundary of the union of SAS balls, and
//! the SAS vertices (points on three spheres outside every other ball,
//! where a probe touches three atoms).
//!
//! SAS ball `i` has centre `a_i` and radius `R_i = r_i + p`. The free set
//! `F` (probe centres that do not enter any atom) is the complement of the
//! open SAS balls; its boundary is made of exposed sphere patches, exposed
//! arcs and vertices. Arcs are found by removing from each circle the
//! angular interval covered by every other ball that meets it.

const std = @import("std");
const Allocator = std.mem.Allocator;
const geom = @import("geom.zig");
const Vec3 = geom.Vec3;

pub const none = std.math.maxInt(u32);

pub const Circle = struct {
    /// Balls, i < j.
    i: u32,
    j: u32,
    /// Centre, unit axis from a_i to a_j, orthonormal frame (u, v) of the
    /// circle's plane, radius.
    o: Vec3,
    e: Vec3,
    u: Vec3,
    v: Vec3,
    rho: f64,
    /// Signed distance of the circle's plane from a_i along e.
    h: f64,
    /// |a_j - a_i|
    d: f64,
    /// Range of this circle's exposed arcs in `Skeleton.arcs`.
    arc_start: u32,
    arc_len: u32,

    pub fn point(self: Circle, theta: f64) Vec3 {
        return geom.add(self.o, geom.add(geom.scale(self.u, self.rho * @cos(theta)), geom.scale(self.v, self.rho * @sin(theta))));
    }

    /// Unit radial direction at angle theta.
    pub fn radial(self: Circle, theta: f64) Vec3 {
        return geom.add(geom.scale(self.u, @cos(theta)), geom.scale(self.v, @sin(theta)));
    }

    /// Angle of the projection of x onto the circle's plane, or null when x
    /// is on the axis.
    pub fn angleOf(self: Circle, x: Vec3) ?f64 {
        const w = geom.sub(x, self.o);
        const wu = geom.dot(w, self.u);
        const wv = geom.dot(w, self.v);
        if (wu * wu + wv * wv <= 1e-24 * (1.0 + self.rho * self.rho)) return null;
        return std.math.atan2(wv, wu);
    }
};

pub const Arc = struct {
    circle: u32,
    /// Angles; t0 < t1 <= t0 + 2 pi. A full circle has t1 = t0 + 2 pi and no
    /// vertices.
    t0: f64,
    t1: f64,
    /// Vertices at t0 and t1 (`none` for a full circle).
    v0: u32,
    v1: u32,

    pub fn full(self: Arc) bool {
        return self.v0 == none;
    }

    /// Whether angle `t` (any branch) lies on the arc.
    pub fn contains(self: Arc, t: f64) bool {
        if (self.full()) return true;
        const two_pi = 2.0 * std.math.pi;
        var s = t - self.t0;
        s = s - two_pi * @floor(s / two_pi);
        return s <= self.t1 - self.t0;
    }
};

pub const Vertex = struct {
    pos: Vec3,
    /// The three balls, ascending.
    balls: [3]u32,
};

pub const Skeleton = struct {
    centers: []const Vec3,
    /// Atom radii r_i.
    radii: []const f64,
    probe: f64,
    /// SAS radii R_i = r_i + p.
    big: []f64,
    /// Ball i lies inside another SAS ball (its sphere is buried).
    nested: []bool,
    /// Neighbours: balls whose SAS spheres meet (CSR).
    nbr_start: []u32,
    nbr: []u32,
    circles: []Circle,
    arcs: []Arc,
    vertices: []Vertex,
    /// Largest SAS radius.
    max_big: f64,
    /// Length scale for tolerances.
    scale: f64,

    pub fn deinit(self: *Skeleton, allocator: Allocator) void {
        allocator.free(self.big);
        allocator.free(self.nested);
        allocator.free(self.nbr_start);
        allocator.free(self.nbr);
        allocator.free(self.circles);
        allocator.free(self.arcs);
        allocator.free(self.vertices);
        self.* = undefined;
    }

    pub fn neighbors(self: *const Skeleton, i: u32) []const u32 {
        return self.nbr[self.nbr_start[i]..self.nbr_start[i + 1]];
    }

    /// Absolute tolerance for "on a sphere" tests.
    pub fn tol(self: *const Skeleton) f64 {
        return 1e-9 * self.scale;
    }

    /// Whether q lies outside every open SAS ball, ignoring the balls in
    /// `skip` (the ones q is constructed on), with a tolerance that counts
    /// points on a sphere as outside. Only balls near q are checked: the
    /// neighbours of `near`.
    pub fn isFree(self: *const Skeleton, q: Vec3, near: u32, skip: []const u32) bool {
        const t = self.tol();
        if (!inList(near, skip)) {
            const rk = self.big[near] - t;
            if (rk > 0 and geom.dist2(q, self.centers[near]) < rk * rk) return false;
        }
        for (self.neighbors(near)) |k| {
            if (inList(k, skip)) continue;
            const rk = self.big[k] - t;
            if (rk > 0 and geom.dist2(q, self.centers[k]) < rk * rk) return false;
        }
        return true;
    }
};

fn inList(k: u32, list: []const u32) bool {
    for (list) |x| {
        if (x == k) return true;
    }
    return false;
}

pub const Error = error{InvalidInput} || Allocator.Error;

const Interval = struct {
    start: f64,
    end: f64,
    ball: u32,
};

fn intervalLess(_: void, a: Interval, b: Interval) bool {
    return a.start < b.start;
}

/// Build the skeleton for atoms with centres `centers`, radii `radii` and
/// probe radius `probe` (> 0).
pub fn build(allocator: Allocator, centers: []const Vec3, radii: []const f64, probe: f64) Error!Skeleton {
    const n = centers.len;
    if (radii.len != n or !(probe > 0.0) or !std.math.isFinite(probe)) return error.InvalidInput;
    for (radii) |r| {
        if (!(r >= 0.0) or !std.math.isFinite(r)) return error.InvalidInput;
    }
    for (centers) |c| {
        for (c) |x| {
            if (!std.math.isFinite(x)) return error.InvalidInput;
        }
    }

    const big = try allocator.alloc(f64, n);
    errdefer allocator.free(big);
    var max_big: f64 = 0.0;
    var extent: f64 = 1.0;
    for (radii, big, centers) |r, *b, c| {
        b.* = r + probe;
        max_big = @max(max_big, b.*);
        for (c) |x| extent = @max(extent, @abs(x));
    }
    const scale = extent + max_big;

    // Neighbour lists.
    const nested = try allocator.alloc(bool, n);
    errdefer allocator.free(nested);
    @memset(nested, false);
    const nbr_start = try allocator.alloc(u32, n + 1);
    errdefer allocator.free(nbr_start);
    var nbr: std.ArrayList(u32) = .empty;
    errdefer nbr.deinit(allocator);
    {
        var grid = if (n > 0) try geom.Grid.init(allocator, centers, 2.0 * max_big) else geom.Grid{ .cell = 1, .items = &.{}, .ranges = .empty };
        defer if (n > 0) grid.deinit(allocator);
        var cand: std.ArrayList(u32) = .empty;
        defer cand.deinit(allocator);
        for (0..n) |i| {
            nbr_start[i] = @intCast(nbr.items.len);
            cand.clearRetainingCapacity();
            try grid.collect(allocator, centers[i], 2.0 * max_big, &cand);
            std.mem.sort(u32, cand.items, {}, std.sort.asc(u32));
            for (cand.items) |j| {
                if (j == i) continue;
                const d = geom.dist(centers[i], centers[j]);
                if (d >= big[i] + big[j]) continue;
                // Ball i inside ball j (ties: the later index is the nested one).
                if (d + big[i] < big[j] or (d + big[i] == big[j] and (big[i] < big[j] or j < i))) nested[i] = true;
                try nbr.append(allocator, j);
            }
        }
        nbr_start[n] = @intCast(nbr.items.len);
    }
    const nbr_slice = try nbr.toOwnedSlice(allocator);
    errdefer allocator.free(nbr_slice);

    var sk: Skeleton = .{
        .centers = centers,
        .radii = radii,
        .probe = probe,
        .big = big,
        .nested = nested,
        .nbr_start = nbr_start,
        .nbr = nbr_slice,
        .circles = &.{},
        .arcs = &.{},
        .vertices = &.{},
        .max_big = max_big,
        .scale = scale,
    };

    var circles: std.ArrayList(Circle) = .empty;
    errdefer circles.deinit(allocator);
    var arcs: std.ArrayList(Arc) = .empty;
    errdefer arcs.deinit(allocator);
    var vertices: std.ArrayList(Vertex) = .empty;
    errdefer vertices.deinit(allocator);
    var vmap: std.AutoHashMapUnmanaged([4]u32, u32) = .empty;
    defer vmap.deinit(allocator);
    var intervals: std.ArrayList(Interval) = .empty;
    defer intervals.deinit(allocator);

    const two_pi = 2.0 * std.math.pi;

    for (0..n) |ii| {
        const i: u32 = @intCast(ii);
        if (nested[i]) continue;
        for (sk.neighbors(i)) |j| {
            if (j <= i or nested[j]) continue;
            const ai = centers[i];
            const aj = centers[j];
            const d = geom.dist(ai, aj);
            if (d >= big[i] + big[j] or d <= @abs(big[i] - big[j]) or d == 0.0) continue;
            const e = geom.scale(geom.sub(aj, ai), 1.0 / d);
            const h = (d * d + big[i] * big[i] - big[j] * big[j]) / (2.0 * d);
            const rho2 = big[i] * big[i] - h * h;
            if (!(rho2 > 0.0)) continue;
            const rho = @sqrt(rho2);
            const o = geom.axpy(ai, h, e);
            const u = geom.orthogonal(e);
            const v = geom.cross(e, u);
            var circle: Circle = .{ .i = i, .j = j, .o = o, .e = e, .u = u, .v = v, .rho = rho, .h = h, .d = d, .arc_start = @intCast(arcs.items.len), .arc_len = 0 };

            // Angular intervals covered by the other balls.
            intervals.clearRetainingCapacity();
            var buried = false;
            for (sk.neighbors(i)) |k| {
                if (k == j or nested[k]) continue;
                const w = geom.sub(centers[k], o);
                const wu = geom.dot(w, u);
                const wv = geom.dot(w, v);
                const m = @sqrt(wu * wu + wv * wv);
                const s = (geom.norm2(w) + rho2 - big[k] * big[k]) / (2.0 * rho);
                if (m <= 1e-15 * scale) {
                    if (s < 0.0) {
                        buried = true;
                        break;
                    }
                    continue;
                }
                const c = s / m;
                if (c >= 1.0) continue;
                if (c <= -1.0) {
                    buried = true;
                    break;
                }
                const half = std.math.acos(c);
                var phi = std.math.atan2(wv, wu);
                if (phi < 0.0) phi += two_pi;
                var start = phi - half;
                if (start < 0.0) start += two_pi;
                try intervals.append(allocator, .{ .start = start, .end = start + 2.0 * half, .ball = k });
            }
            if (buried) continue;

            if (intervals.items.len == 0) {
                try arcs.append(allocator, .{ .circle = @intCast(circles.items.len), .t0 = 0.0, .t1 = two_pi, .v0 = none, .v1 = none });
                circle.arc_len = 1;
                try circles.append(allocator, circle);
                continue;
            }

            // Gaps of the union of the intervals: sweep three periods, keep
            // the gaps in the middle one.
            std.mem.sort(Interval, intervals.items, {}, intervalLess);
            const m0 = intervals.items.len;
            const s0 = intervals.items[0].start;
            var cur_end: f64 = -std.math.inf(f64);
            var cur_ball: u32 = none;
            var period: usize = 0;
            while (period < 3) : (period += 1) {
                const shift = two_pi * @as(f64, @floatFromInt(period));
                for (intervals.items[0..m0]) |iv| {
                    const st = iv.start + shift;
                    const en = iv.end + shift;
                    if (st > cur_end and cur_ball != none) {
                        // Gap (cur_end, st).
                        if (cur_end >= s0 + two_pi and st <= s0 + 2.0 * two_pi) {
                            const va = try vertexAt(allocator, &vmap, &vertices, centers, circle, cur_end, .{ i, j, cur_ball });
                            const vb = try vertexAt(allocator, &vmap, &vertices, centers, circle, st, .{ i, j, iv.ball });
                            try arcs.append(allocator, .{
                                .circle = @intCast(circles.items.len),
                                .t0 = cur_end - two_pi,
                                .t1 = st - two_pi,
                                .v0 = va,
                                .v1 = vb,
                            });
                            circle.arc_len += 1;
                        }
                    }
                    if (en > cur_end) {
                        cur_end = en;
                        cur_ball = iv.ball;
                    }
                }
            }
            if (circle.arc_len > 0) try circles.append(allocator, circle);
        }
    }

    sk.circles = try circles.toOwnedSlice(allocator);
    errdefer allocator.free(sk.circles);
    sk.arcs = try arcs.toOwnedSlice(allocator);
    errdefer allocator.free(sk.arcs);
    sk.vertices = try vertices.toOwnedSlice(allocator);
    return sk;
}

fn sort3(b: [3]u32) [3]u32 {
    var x = b;
    if (x[0] > x[1]) std.mem.swap(u32, &x[0], &x[1]);
    if (x[1] > x[2]) std.mem.swap(u32, &x[1], &x[2]);
    if (x[0] > x[1]) std.mem.swap(u32, &x[0], &x[1]);
    return x;
}

fn vertexAt(
    allocator: Allocator,
    vmap: *std.AutoHashMapUnmanaged([4]u32, u32),
    vertices: *std.ArrayList(Vertex),
    centers: []const Vec3,
    circle: Circle,
    theta: f64,
    balls: [3]u32,
) Allocator.Error!u32 {
    const pos = circle.point(theta);
    const s = sort3(balls);
    const a = centers[s[0]];
    const side = geom.dot(geom.cross(geom.sub(centers[s[1]], a), geom.sub(centers[s[2]], a)), geom.sub(pos, a)) > 0.0;
    const key: [4]u32 = .{ s[0], s[1], s[2], @intFromBool(side) };
    const gop = try vmap.getOrPut(allocator, key);
    if (!gop.found_existing) {
        gop.value_ptr.* = @intCast(vertices.items.len);
        try vertices.append(allocator, .{ .pos = pos, .balls = s });
    }
    return gop.value_ptr.*;
}

const testing = std.testing;

test "two balls: one full free circle, no vertices" {
    const c = [_]Vec3{ .{ 0, 0, 0 }, .{ 3, 0, 0 } };
    const r = [_]f64{ 1.5, 1.5 };
    var sk = try build(testing.allocator, &c, &r, 1.0);
    defer sk.deinit(testing.allocator);
    try testing.expectEqual(@as(usize, 1), sk.circles.len);
    try testing.expectEqual(@as(usize, 1), sk.arcs.len);
    try testing.expect(sk.arcs[0].full());
    try testing.expectEqual(@as(usize, 0), sk.vertices.len);
    try testing.expectApproxEqAbs(@as(f64, 1.5), sk.circles[0].h, 1e-12);
    try testing.expectApproxEqAbs(@sqrt(2.5 * 2.5 - 1.5 * 1.5), sk.circles[0].rho, 1e-12);
}

test "three balls in a triangle: three circles, two vertices, each arc ends at both" {
    const c = [_]Vec3{ .{ 0, 0, 0 }, .{ 3, 0, 0 }, .{ 1.5, 2.6, 0 } };
    const r = [_]f64{ 1.5, 1.5, 1.5 };
    var sk = try build(testing.allocator, &c, &r, 1.0);
    defer sk.deinit(testing.allocator);
    try testing.expectEqual(@as(usize, 3), sk.circles.len);
    try testing.expectEqual(@as(usize, 2), sk.vertices.len);
    try testing.expectEqual(@as(usize, 3), sk.arcs.len);
    for (sk.vertices) |vx| {
        for (vx.balls) |b| {
            try testing.expectApproxEqAbs(sk.big[b], geom.dist(vx.pos, c[b]), 1e-9);
        }
        try testing.expect(sk.isFree(vx.pos, vx.balls[0], &vx.balls));
    }
    for (sk.arcs) |a| {
        try testing.expect(!a.full());
        try testing.expect(a.v0 != a.v1);
    }
}

test "buried circle is dropped" {
    // A big fourth ball swallows the circle between the first two.
    const c = [_]Vec3{ .{ 0, 0, 0 }, .{ 2, 0, 0 }, .{ 1, 0, 0.2 } };
    const r = [_]f64{ 1.0, 1.0, 2.5 };
    var sk = try build(testing.allocator, &c, &r, 0.5);
    defer sk.deinit(testing.allocator);
    for (sk.circles) |ci| {
        try testing.expect(!(ci.i == 0 and ci.j == 1));
    }
}
