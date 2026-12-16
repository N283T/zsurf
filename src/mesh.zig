//! Triangle mesh of the SES by marching tetrahedra over the exact field
//! f(x) = dist(x, F) - p. The excluded region is {f >= 0}. Each cube of the
//! grid is split into six tetrahedra along its main diagonal (the Kuhn
//! split, conforming across cubes). Mesh vertices lie on grid edges and are
//! placed on the exact surface by root finding on f, so their error does
//! not depend on the grid step; only the faceting does.

const std = @import("std");
const Allocator = std.mem.Allocator;
const geom = @import("geom.zig");
const Vec3 = geom.Vec3;
const Field = @import("field.zig").Field;

pub const Mesh = struct {
    vertices: []Vec3,
    triangles: [][3]u32,

    pub fn deinit(self: *Mesh, allocator: Allocator) void {
        allocator.free(self.vertices);
        allocator.free(self.triangles);
    }

    pub fn area(self: Mesh) f64 {
        var s: f64 = 0.0;
        for (self.triangles) |t| {
            const a = self.vertices[t[0]];
            s += 0.5 * geom.norm(geom.cross(geom.sub(self.vertices[t[1]], a), geom.sub(self.vertices[t[2]], a)));
        }
        return s;
    }

    /// Enclosed volume (divergence theorem; triangles face outward).
    pub fn volume(self: Mesh) f64 {
        var s: f64 = 0.0;
        for (self.triangles) |t| {
            s += geom.dot(self.vertices[t[0]], geom.cross(self.vertices[t[1]], self.vertices[t[2]]));
        }
        return s / 6.0;
    }

    /// Write as ASCII PLY (`.ply`) or Wavefront OBJ (anything else).
    pub fn write(self: Mesh, w: *std.Io.Writer, format: Format) std.Io.Writer.Error!void {
        switch (format) {
            .ply => {
                try w.print("ply\nformat ascii 1.0\ncomment zsurf solvent-excluded surface\nelement vertex {d}\nproperty float x\nproperty float y\nproperty float z\nelement face {d}\nproperty list uchar int vertex_indices\nend_header\n", .{ self.vertices.len, self.triangles.len });
                for (self.vertices) |v| try w.print("{d:.4} {d:.4} {d:.4}\n", .{ v[0], v[1], v[2] });
                for (self.triangles) |t| try w.print("3 {d} {d} {d}\n", .{ t[0], t[1], t[2] });
            },
            .obj => {
                try w.print("# zsurf solvent-excluded surface\n", .{});
                for (self.vertices) |v| try w.print("v {d:.4} {d:.4} {d:.4}\n", .{ v[0], v[1], v[2] });
                for (self.triangles) |t| try w.print("f {d} {d} {d}\n", .{ t[0] + 1, t[1] + 1, t[2] + 1 });
            },
        }
    }
};

pub const Format = enum { ply, obj };

pub fn formatOf(path: []const u8) Format {
    return if (std.ascii.endsWithIgnoreCase(path, ".ply")) .ply else .obj;
}

/// The six tetrahedra of a cube (corner index = x + 2y + 4z), each a path
/// 0 -> e_a -> e_a + e_b -> 7 over a permutation of the axes.
const kuhn = [6][4]u3{
    .{ 0, 1, 3, 7 },
    .{ 0, 1, 5, 7 },
    .{ 0, 2, 3, 7 },
    .{ 0, 2, 6, 7 },
    .{ 0, 4, 5, 7 },
    .{ 0, 4, 6, 7 },
};

const Builder = struct {
    allocator: Allocator,
    fld: *const Field,
    probe: f64,
    cap: f64,
    lo: Vec3,
    h: f64,
    n: [3]usize,
    values: []f64,
    vertices: std.ArrayList(Vec3) = .empty,
    triangles: std.ArrayList([3]u32) = .empty,
    edges: std.AutoHashMapUnmanaged(u64, u32) = .empty,

    fn f(self: *const Builder, x: Vec3) f64 {
        return self.fld.distanceCapped(x, self.cap) - self.probe;
    }

    fn index(self: *const Builder, i: usize, j: usize, k: usize) usize {
        return i + self.n[0] * (j + self.n[1] * k);
    }

    fn pos(self: *const Builder, g: usize) Vec3 {
        const i = g % self.n[0];
        const j = (g / self.n[0]) % self.n[1];
        const k = g / (self.n[0] * self.n[1]);
        return .{
            self.lo[0] + self.h * @as(f64, @floatFromInt(i)),
            self.lo[1] + self.h * @as(f64, @floatFromInt(j)),
            self.lo[2] + self.h * @as(f64, @floatFromInt(k)),
        };
    }

    /// The mesh vertex on the grid edge (a inside, b outside).
    fn edgeVertex(self: *Builder, a: usize, b: usize) Allocator.Error!u32 {
        const key = (@as(u64, @min(a, b)) << 32) | @as(u64, @max(a, b));
        const gop = try self.edges.getOrPut(self.allocator, key);
        if (gop.found_existing) return gop.value_ptr.*;
        // Illinois (modified regula falsi) on f along the edge.
        const pa = self.pos(a);
        const pb = self.pos(b);
        var s0: f64 = 0.0;
        var f0 = self.values[a];
        var s1: f64 = 1.0;
        var f1 = self.values[b];
        var side: i8 = 0;
        var s = f0 / (f0 - f1);
        for (0..40) |_| {
            s = (s0 * f1 - s1 * f0) / (f1 - f0);
            const fs = self.f(geom.add(pa, geom.scale(geom.sub(pb, pa), s)));
            if (@abs(fs) < 1e-7 or s1 - s0 < 1e-9) break;
            if (fs >= 0.0) {
                s0 = s;
                f0 = fs;
                if (side == -1) f1 *= 0.5;
                side = -1;
            } else {
                s1 = s;
                f1 = fs;
                if (side == 1) f0 *= 0.5;
                side = 1;
            }
        }
        const id: u32 = @intCast(self.vertices.items.len);
        try self.vertices.append(self.allocator, geom.add(pa, geom.scale(geom.sub(pb, pa), s)));
        gop.value_ptr.* = id;
        return id;
    }

    /// Add a triangle, oriented so that its normal points along `out`.
    fn emit(self: *Builder, t: [3]u32, out: Vec3) Allocator.Error!void {
        const v = self.vertices.items;
        const nrm = geom.cross(geom.sub(v[t[1]], v[t[0]]), geom.sub(v[t[2]], v[t[0]]));
        if (t[0] == t[1] or t[1] == t[2] or t[0] == t[2]) return;
        if (geom.dot(nrm, out) >= 0.0) {
            try self.triangles.append(self.allocator, t);
        } else {
            try self.triangles.append(self.allocator, .{ t[0], t[2], t[1] });
        }
    }

    fn tet(self: *Builder, g: [4]usize) Allocator.Error!void {
        var ins: [4]usize = undefined;
        var outs: [4]usize = undefined;
        var ni: usize = 0;
        var no: usize = 0;
        for (g) |x| {
            if (self.values[x] >= 0.0) {
                ins[ni] = x;
                ni += 1;
            } else {
                outs[no] = x;
                no += 1;
            }
        }
        if (ni == 0 or no == 0) return;
        var ci: Vec3 = @splat(0.0);
        for (ins[0..ni]) |x| ci = geom.add(ci, geom.scale(self.pos(x), 1.0 / @as(f64, @floatFromInt(ni))));
        var co: Vec3 = @splat(0.0);
        for (outs[0..no]) |x| co = geom.add(co, geom.scale(self.pos(x), 1.0 / @as(f64, @floatFromInt(no))));
        const out = geom.sub(co, ci);
        switch (ni) {
            1 => try self.emit(.{
                try self.edgeVertex(ins[0], outs[0]),
                try self.edgeVertex(ins[0], outs[1]),
                try self.edgeVertex(ins[0], outs[2]),
            }, out),
            3 => try self.emit(.{
                try self.edgeVertex(ins[0], outs[0]),
                try self.edgeVertex(ins[1], outs[0]),
                try self.edgeVertex(ins[2], outs[0]),
            }, out),
            else => {
                const q = [4]u32{
                    try self.edgeVertex(ins[0], outs[0]),
                    try self.edgeVertex(ins[0], outs[1]),
                    try self.edgeVertex(ins[1], outs[1]),
                    try self.edgeVertex(ins[1], outs[0]),
                };
                try self.emit(.{ q[0], q[1], q[2] }, out);
                try self.emit(.{ q[0], q[2], q[3] }, out);
            },
        }
    }
};

/// Mesh the SES of the balls (centers, radii) for probe radius `probe` on a
/// grid of step `h`.
pub fn build(allocator: Allocator, fld: *const Field, probe: f64, h: f64) Allocator.Error!Mesh {
    const sk = fld.sk;
    var lo: Vec3 = @splat(std.math.inf(f64));
    var hi: Vec3 = @splat(-std.math.inf(f64));
    for (sk.centers, sk.radii) |c, r| {
        for (0..3) |k| {
            lo[k] = @min(lo[k], c[k] - r);
            hi[k] = @max(hi[k], c[k] + r);
        }
    }
    var n: [3]usize = undefined;
    for (0..3) |k| {
        lo[k] -= 1.5 * h;
        n[k] = @as(usize, @intFromFloat(@ceil((hi[k] + 1.5 * h - lo[k]) / h))) + 1;
    }
    var b: Builder = .{
        .allocator = allocator,
        .fld = fld,
        .probe = probe,
        .cap = probe + 2.0 * h,
        .lo = lo,
        .h = h,
        .n = n,
        .values = try allocator.alloc(f64, n[0] * n[1] * n[2]),
    };
    defer allocator.free(b.values);
    defer b.edges.deinit(allocator);
    errdefer b.vertices.deinit(allocator);
    errdefer b.triangles.deinit(allocator);
    for (0..n[2]) |k| for (0..n[1]) |j| for (0..n[0]) |i| {
        const g = b.index(i, j, k);
        b.values[g] = b.f(b.pos(g));
    };
    for (0..n[2] - 1) |k| for (0..n[1] - 1) |j| for (0..n[0] - 1) |i| {
        var corner: [8]usize = undefined;
        var any_in = false;
        var any_out = false;
        for (0..8) |c| {
            corner[c] = b.index(i + (c & 1), j + ((c >> 1) & 1), k + ((c >> 2) & 1));
            if (b.values[corner[c]] >= 0.0) any_in = true else any_out = true;
        }
        if (!(any_in and any_out)) continue;
        for (kuhn) |t| try b.tet(.{ corner[t[0]], corner[t[1]], corner[t[2]], corner[t[3]] });
    };
    return .{
        .vertices = try b.vertices.toOwnedSlice(allocator),
        .triangles = try b.triangles.toOwnedSlice(allocator),
    };
}

test "mesh of one ball approximates the sphere" {
    const skeleton = @import("skeleton.zig");
    const allocator = std.testing.allocator;
    const centers = [_]Vec3{.{ 0, 0, 0 }};
    const radii = [_]f64{2.0};
    var sk = try skeleton.build(allocator, &centers, &radii, 1.4);
    defer sk.deinit(allocator);
    var fld = try Field.init(allocator, &sk);
    defer fld.deinit(allocator);
    var m = try build(allocator, &fld, 1.4, 0.1);
    defer m.deinit(allocator);
    for (m.vertices) |v| try std.testing.expectApproxEqAbs(2.0, geom.norm(v), 1e-5);
    const a = 4.0 * std.math.pi * 4.0;
    const v = 4.0 / 3.0 * std.math.pi * 8.0;
    try std.testing.expectApproxEqRel(a, m.area(), 5e-3);
    try std.testing.expectApproxEqRel(v, m.volume(), 5e-3);
}
