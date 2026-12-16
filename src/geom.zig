//! Small vector helpers and a uniform spatial grid.

const std = @import("std");
const Allocator = std.mem.Allocator;

pub const Vec3 = [3]f64;

pub inline fn add(a: Vec3, b: Vec3) Vec3 {
    return .{ a[0] + b[0], a[1] + b[1], a[2] + b[2] };
}

pub inline fn sub(a: Vec3, b: Vec3) Vec3 {
    return .{ a[0] - b[0], a[1] - b[1], a[2] - b[2] };
}

pub inline fn scale(a: Vec3, s: f64) Vec3 {
    return .{ a[0] * s, a[1] * s, a[2] * s };
}

/// `a + s * b`
pub inline fn axpy(a: Vec3, s: f64, b: Vec3) Vec3 {
    return .{ a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2] };
}

pub inline fn dot(a: Vec3, b: Vec3) f64 {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

pub inline fn cross(a: Vec3, b: Vec3) Vec3 {
    return .{
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    };
}

pub inline fn norm2(a: Vec3) f64 {
    return dot(a, a);
}

pub inline fn norm(a: Vec3) f64 {
    return @sqrt(dot(a, a));
}

pub inline fn dist(a: Vec3, b: Vec3) f64 {
    return norm(sub(a, b));
}

pub inline fn dist2(a: Vec3, b: Vec3) f64 {
    return norm2(sub(a, b));
}

/// `a / |a|`; the zero vector stays zero.
pub inline fn normalize(a: Vec3) Vec3 {
    const n = norm(a);
    if (n == 0.0) return a;
    return scale(a, 1.0 / n);
}

/// A unit vector orthogonal to the unit vector `e`.
pub fn orthogonal(e: Vec3) Vec3 {
    // Cross with the coordinate axis least aligned with e.
    const ax = @abs(e[0]);
    const ay = @abs(e[1]);
    const az = @abs(e[2]);
    const axis: Vec3 = if (ax <= ay and ax <= az) .{ 1, 0, 0 } else if (ay <= az) .{ 0, 1, 0 } else .{ 0, 0, 1 };
    return normalize(cross(e, axis));
}

/// Solid angle of the spherical triangle with unit vertices a, b, c
/// (Van Oosterom & Strackee), in [0, 2pi).
pub fn solidAngle(a: Vec3, b: Vec3, c: Vec3) f64 {
    const num = @abs(dot(a, cross(b, c)));
    const den = 1.0 + dot(a, b) + dot(b, c) + dot(c, a);
    var omega = 2.0 * std.math.atan2(num, den);
    if (omega < 0.0) omega += 2.0 * std.math.pi;
    return omega;
}

/// Uniform grid over points: items are bucketed by cell, cells found
/// through a hash map. Queries visit every cell a ball touches.
pub const Grid = struct {
    cell: f64,
    /// Item indices sorted by cell.
    items: []u32,
    /// Cell key -> range in `items`.
    ranges: std.AutoHashMapUnmanaged([3]i32, [2]u32),

    pub fn init(allocator: Allocator, points: []const Vec3, cell: f64) Allocator.Error!Grid {
        std.debug.assert(cell > 0.0);
        const n = points.len;
        const keyed = try allocator.alloc(struct { key: [3]i32, idx: u32 }, n);
        defer allocator.free(keyed);
        for (points, 0..) |p, i| keyed[i] = .{ .key = keyOf(p, cell), .idx = @intCast(i) };
        const Ctx = struct {
            fn less(_: void, a: @TypeOf(keyed[0]), b: @TypeOf(keyed[0])) bool {
                for (0..3) |k| {
                    if (a.key[k] != b.key[k]) return a.key[k] < b.key[k];
                }
                return a.idx < b.idx;
            }
        };
        std.mem.sort(@TypeOf(keyed[0]), keyed, {}, Ctx.less);
        const items = try allocator.alloc(u32, n);
        errdefer allocator.free(items);
        var ranges: std.AutoHashMapUnmanaged([3]i32, [2]u32) = .empty;
        errdefer ranges.deinit(allocator);
        var start: usize = 0;
        while (start < n) {
            var end = start;
            while (end < n and std.mem.eql(i32, &keyed[end].key, &keyed[start].key)) : (end += 1) {
                items[end] = keyed[end].idx;
            }
            try ranges.put(allocator, keyed[start].key, .{ @intCast(start), @intCast(end) });
            start = end;
        }
        return .{ .cell = cell, .items = items, .ranges = ranges };
    }

    pub fn deinit(self: *Grid, allocator: Allocator) void {
        allocator.free(self.items);
        self.ranges.deinit(allocator);
        self.* = undefined;
    }

    pub fn keyOf(p: Vec3, cell: f64) [3]i32 {
        var k: [3]i32 = undefined;
        for (0..3) |a| {
            const f = @floor(p[a] / cell);
            k[a] = @intFromFloat(std.math.clamp(f, -1.0e9, 1.0e9));
        }
        return k;
    }

    /// Calls `visit(ctx, index)` for every item in a cell that the ball
    /// `B(center, radius)` touches (a superset of the items within
    /// `radius`).
    pub fn query(self: *const Grid, center: Vec3, radius: f64, ctx: anytype, comptime visit: fn (@TypeOf(ctx), u32) void) void {
        const lo = keyOf(sub(center, .{ radius, radius, radius }), self.cell);
        const hi = keyOf(add(center, .{ radius, radius, radius }), self.cell);
        var x = lo[0];
        while (x <= hi[0]) : (x += 1) {
            var y = lo[1];
            while (y <= hi[1]) : (y += 1) {
                var z = lo[2];
                while (z <= hi[2]) : (z += 1) {
                    if (self.ranges.get(.{ x, y, z })) |r| {
                        for (self.items[r[0]..r[1]]) |idx| visit(ctx, idx);
                    }
                }
            }
        }
    }

    /// Appends to `out` the items in cells touched by `B(center, radius)`.
    pub fn collect(self: *const Grid, allocator: Allocator, center: Vec3, radius: f64, out: *std.ArrayList(u32)) Allocator.Error!void {
        const lo = keyOf(sub(center, .{ radius, radius, radius }), self.cell);
        const hi = keyOf(add(center, .{ radius, radius, radius }), self.cell);
        var x = lo[0];
        while (x <= hi[0]) : (x += 1) {
            var y = lo[1];
            while (y <= hi[1]) : (y += 1) {
                var z = lo[2];
                while (z <= hi[2]) : (z += 1) {
                    if (self.ranges.get(.{ x, y, z })) |r| try out.appendSlice(allocator, self.items[r[0]..r[1]]);
                }
            }
        }
    }
};

const testing = std.testing;

test "solidAngle of an octant" {
    const o = solidAngle(.{ 1, 0, 0 }, .{ 0, 1, 0 }, .{ 0, 0, 1 });
    try testing.expectApproxEqAbs(std.math.pi / 2.0, o, 1e-14);
}

test "grid collect finds nearby points" {
    const pts = [_]Vec3{ .{ 0, 0, 0 }, .{ 0.5, 0, 0 }, .{ 10, 10, 10 }, .{ -0.2, 0.3, 0.1 } };
    var g = try Grid.init(testing.allocator, &pts, 1.0);
    defer g.deinit(testing.allocator);
    var out: std.ArrayList(u32) = .empty;
    defer out.deinit(testing.allocator);
    try g.collect(testing.allocator, .{ 0, 0, 0 }, 1.0, &out);
    var found: [4]bool = @splat(false);
    for (out.items) |i| found[i] = true;
    try testing.expect(found[0] and found[1] and found[3] and !found[2]);
}
