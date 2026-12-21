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

pub const BuildOptions = struct {
    /// Number of worker threads for grid evaluation and edge root-finding
    /// (1 = single-threaded, 0 = auto CPU count). Output vertices and
    /// triangles are bit-for-bit identical for any thread count.
    threads: usize = 1,
};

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

    /// Write as ASCII PLY (`.ply`), glTF 2.0 Binary (`.glb`), or Wavefront OBJ.
    pub fn write(self: Mesh, allocator: Allocator, w: *std.Io.Writer, format: Format) (std.Io.Writer.Error || Allocator.Error)!void {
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
            .glb => try self.writeGlb(allocator, w),
        }
    }

    /// Write a self-contained glTF 2.0 Binary (`.glb`) containing `POSITION`,
    /// area-weighted smooth outward `NORMAL`, and `INDICES` buffers.
    pub fn writeGlb(self: Mesh, allocator: Allocator, w: *std.Io.Writer) (std.Io.Writer.Error || Allocator.Error)!void {
        const n_verts = self.vertices.len;
        const n_tris = self.triangles.len;
        const n_indices = n_tris * 3;

        // Compute area-weighted smooth outward vertex normals.
        const accum = try allocator.alloc(Vec3, n_verts);
        defer allocator.free(accum);
        @memset(accum, @as(Vec3, @splat(0.0)));
        for (self.triangles) |t| {
            const a = self.vertices[t[0]];
            const nrm = geom.cross(geom.sub(self.vertices[t[1]], a), geom.sub(self.vertices[t[2]], a));
            accum[t[0]] = geom.add(accum[t[0]], nrm);
            accum[t[1]] = geom.add(accum[t[1]], nrm);
            accum[t[2]] = geom.add(accum[t[2]], nrm);
        }

        // Convert positions to f32 and compute exact f32 min/max bounds
        // required by the glTF 2.0 specification for POSITION accessors.
        const pos_f32 = try allocator.alloc([3]f32, n_verts);
        defer allocator.free(pos_f32);
        const nrm_f32 = try allocator.alloc([3]f32, n_verts);
        defer allocator.free(nrm_f32);

        var min_p: [3]f32 = .{ std.math.inf(f32), std.math.inf(f32), std.math.inf(f32) };
        var max_p: [3]f32 = .{ -std.math.inf(f32), -std.math.inf(f32), -std.math.inf(f32) };
        for (self.vertices, pos_f32, accum, nrm_f32) |v, *p_out, n_acc, *n_out| {
            const p: [3]f32 = .{ @floatCast(v[0]), @floatCast(v[1]), @floatCast(v[2]) };
            p_out.* = p;
            for (0..3) |d| {
                min_p[d] = @min(min_p[d], p[d]);
                max_p[d] = @max(max_p[d], p[d]);
            }
            const len = geom.norm(n_acc);
            if (len > 0.0) {
                const inv = 1.0 / len;
                n_out.* = .{
                    @floatCast(n_acc[0] * inv),
                    @floatCast(n_acc[1] * inv),
                    @floatCast(n_acc[2] * inv),
                };
            } else {
                n_out.* = .{ 0.0, 1.0, 0.0 };
            }
        }
        if (n_verts == 0) {
            min_p = .{ 0.0, 0.0, 0.0 };
            max_p = .{ 0.0, 0.0, 0.0 };
        }

        const pos_bytes: usize = n_verts * 12;
        const nrm_bytes: usize = n_verts * 12;
        const idx_bytes: usize = n_indices * 4;
        const bin_bytes: usize = pos_bytes + nrm_bytes + idx_bytes;

        var json_buf: std.Io.Writer.Allocating = .init(allocator);
        defer json_buf.deinit();
        const jw = &json_buf.writer;
        if (n_verts > 0 and n_tris > 0) {
            jw.print(
                \\{{"asset":{{"version":"2.0","generator":"zsurf"}},"scene":0,"scenes":[{{"nodes":[0]}}],"nodes":[{{"mesh":0,"name":"SES"}}],"meshes":[{{"name":"SES","primitives":[{{"attributes":{{"POSITION":0,"NORMAL":1}},"indices":2,"mode":4}}]}}],"accessors":[{{"bufferView":0,"componentType":5126,"count":{d},"type":"VEC3","min":[{d},{d},{d}],"max":[{d},{d},{d}]}},{{"bufferView":1,"componentType":5126,"count":{d},"type":"VEC3"}},{{"bufferView":2,"componentType":5125,"count":{d},"type":"SCALAR"}}],"bufferViews":[{{"buffer":0,"byteOffset":0,"byteLength":{d},"target":34962}},{{"buffer":0,"byteOffset":{d},"byteLength":{d},"target":34962}},{{"buffer":0,"byteOffset":{d},"byteLength":{d},"target":34963}}],"buffers":[{{"byteLength":{d}}}]}}
            , .{
                n_verts,
                min_p[0],
                min_p[1],
                min_p[2],
                max_p[0],
                max_p[1],
                max_p[2],
                n_verts,
                n_indices,
                pos_bytes,
                pos_bytes,
                nrm_bytes,
                pos_bytes + nrm_bytes,
                idx_bytes,
                bin_bytes,
            }) catch return error.OutOfMemory;
        } else {
            jw.writeAll(
                \\{"asset":{"version":"2.0","generator":"zsurf"},"scene":0,"scenes":[{"nodes":[]}]}
            ) catch return error.OutOfMemory;
        }

        const json_raw = json_buf.written();
        const json_pad: usize = (4 - (json_raw.len & 3)) & 3;
        const json_chunk_len: usize = json_raw.len + json_pad;
        const has_bin = n_verts > 0 and n_tris > 0;
        const bin_pad: usize = if (has_bin) (4 - (bin_bytes & 3)) & 3 else 0;
        const bin_chunk_len: usize = if (has_bin) bin_bytes + bin_pad else 0;
        const total_len: usize = 12 + 8 + json_chunk_len + (if (has_bin) 8 + bin_chunk_len else 0);

        // 12-byte GLB header: magic ("glTF"), version (2), total length.
        try w.writeInt(u32, 0x46546C67, .little);
        try w.writeInt(u32, 2, .little);
        try w.writeInt(u32, @intCast(total_len), .little);

        // Chunk 0: JSON (space-padded to 4-byte alignment).
        try w.writeInt(u32, @intCast(json_chunk_len), .little);
        try w.writeInt(u32, 0x4E4F534A, .little);
        try w.writeAll(json_raw);
        for (0..json_pad) |_| try w.writeByte(' ');

        // Chunk 1: BIN (little-endian POSITION, NORMAL, INDICES).
        if (has_bin) {
            try w.writeInt(u32, @intCast(bin_chunk_len), .little);
            try w.writeInt(u32, 0x004E4942, .little);
            for (pos_f32) |p| {
                try w.writeInt(u32, @bitCast(p[0]), .little);
                try w.writeInt(u32, @bitCast(p[1]), .little);
                try w.writeInt(u32, @bitCast(p[2]), .little);
            }
            for (nrm_f32) |n| {
                try w.writeInt(u32, @bitCast(n[0]), .little);
                try w.writeInt(u32, @bitCast(n[1]), .little);
                try w.writeInt(u32, @bitCast(n[2]), .little);
            }
            for (self.triangles) |t| {
                try w.writeInt(u32, t[0], .little);
                try w.writeInt(u32, t[1], .little);
                try w.writeInt(u32, t[2], .little);
            }
            for (0..bin_pad) |_| try w.writeByte(0);
        }
    }
};

pub const Format = enum { ply, obj, glb };

pub fn formatOf(path: []const u8) Format {
    if (std.ascii.endsWithIgnoreCase(path, ".ply")) return .ply;
    if (std.ascii.endsWithIgnoreCase(path, ".glb")) return .glb;
    return .obj;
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

const TriSpec = struct {
    t: [3]u32,
    out: Vec3,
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
    edge_pairs: std.ArrayList([2]usize) = .empty,
    tri_specs: std.ArrayList(TriSpec) = .empty,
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

    /// Assign a deterministic sequential vertex ID to the crossing edge (a inside, b outside).
    fn registerEdge(self: *Builder, a: usize, b: usize) Allocator.Error!u32 {
        const key = (@as(u64, @min(a, b)) << 32) | @as(u64, @max(a, b));
        const gop = try self.edges.getOrPut(self.allocator, key);
        if (gop.found_existing) return gop.value_ptr.*;
        const id: u32 = @intCast(self.edge_pairs.items.len);
        try self.edge_pairs.append(self.allocator, .{ a, b });
        gop.value_ptr.* = id;
        return id;
    }

    /// Root-find the exact SES point on the grid edge (a inside, b outside).
    fn solveEdge(self: *const Builder, a: usize, b: usize) Vec3 {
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
        return geom.add(pa, geom.scale(geom.sub(pb, pa), s));
    }

    fn recordTri(self: *Builder, t: [3]u32, out: Vec3) Allocator.Error!void {
        if (t[0] == t[1] or t[1] == t[2] or t[0] == t[2]) return;
        try self.tri_specs.append(self.allocator, .{ .t = t, .out = out });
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
            1 => try self.recordTri(.{
                try self.registerEdge(ins[0], outs[0]),
                try self.registerEdge(ins[0], outs[1]),
                try self.registerEdge(ins[0], outs[2]),
            }, out),
            3 => try self.recordTri(.{
                try self.registerEdge(ins[0], outs[0]),
                try self.registerEdge(ins[1], outs[0]),
                try self.registerEdge(ins[2], outs[0]),
            }, out),
            else => {
                const q = [4]u32{
                    try self.registerEdge(ins[0], outs[0]),
                    try self.registerEdge(ins[0], outs[1]),
                    try self.registerEdge(ins[1], outs[1]),
                    try self.registerEdge(ins[1], outs[0]),
                };
                try self.recordTri(.{ q[0], q[1], q[2] }, out);
                try self.recordTri(.{ q[0], q[2], q[3] }, out);
            },
        }
    }
};

fn resolveWorkers(requested: usize, work_items: usize, auto_threshold: usize) usize {
    if (work_items <= 1) return 1;
    const target: usize = if (requested == 0)
        (if (work_items >= auto_threshold) (std.Thread.getCpuCount() catch 1) else 1)
    else
        requested;
    return @max(@as(usize, 1), @min(target, work_items));
}

/// Mesh the SES of the balls (centers, radii) for probe radius `probe` on a
/// grid of step `h`.
pub fn build(allocator: Allocator, fld: *const Field, probe: f64, h: f64) Allocator.Error!Mesh {
    return buildWithOptions(allocator, fld, probe, h, .{});
}

/// Mesh the SES with explicit options (including worker thread count).
/// Vertices and triangles are bit-for-bit identical for any thread count.
pub fn buildWithOptions(allocator: Allocator, fld: *const Field, probe: f64, h: f64, options: BuildOptions) Allocator.Error!Mesh {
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
    defer b.edge_pairs.deinit(allocator);
    defer b.tri_specs.deinit(allocator);

    // Phase 1: evaluate f(x) at all grid nodes (parallelized over z-slices).
    const grid_workers = resolveWorkers(options.threads, n[2], 8);
    if (grid_workers <= 1) {
        for (0..n[2]) |k| for (0..n[1]) |j| for (0..n[0]) |i| {
            const g = b.index(i, j, k);
            b.values[g] = b.f(b.pos(g));
        };
    } else {
        var next_z = std.atomic.Value(usize).init(0);
        const GridWork = struct {
            b: *const Builder,
            values: []f64,
            next_z: *std.atomic.Value(usize),

            fn run(w: *const @This()) void {
                const nz = w.b.n[2];
                const ny = w.b.n[1];
                const nx = w.b.n[0];
                while (true) {
                    const k = w.next_z.fetchAdd(1, .monotonic);
                    if (k >= nz) break;
                    for (0..ny) |j| for (0..nx) |i| {
                        const g = w.b.index(i, j, k);
                        w.values[g] = w.b.f(w.b.pos(g));
                    };
                }
            }
        };
        const work: GridWork = .{ .b = &b, .values = b.values, .next_z = &next_z };
        const spawned = try allocator.alloc(std.Thread, grid_workers - 1);
        defer allocator.free(spawned);
        var n_spawned: usize = 0;
        defer for (spawned[0..n_spawned]) |t| t.join();
        for (spawned) |*slot| {
            slot.* = std.Thread.spawn(.{}, GridWork.run, .{&work}) catch break;
            n_spawned += 1;
        }
        work.run();
        for (spawned[0..n_spawned]) |t| t.join();
        n_spawned = 0;
    }

    // Phase 2a: deterministic sequential scan of active cubes to register
    // unique crossing edges and triangle topology in exact canonical order.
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

    // Phase 2b: parallel Illinois root-finding on all unique crossing edges.
    const vertices = try allocator.alloc(Vec3, b.edge_pairs.items.len);
    errdefer allocator.free(vertices);
    const edge_workers = resolveWorkers(options.threads, b.edge_pairs.items.len, 256);
    if (edge_workers <= 1) {
        for (b.edge_pairs.items, vertices) |pair, *v| {
            v.* = b.solveEdge(pair[0], pair[1]);
        }
    } else {
        var next_edge = std.atomic.Value(usize).init(0);
        const EdgeWork = struct {
            b: *const Builder,
            pairs: []const [2]usize,
            vertices: []Vec3,
            next_edge: *std.atomic.Value(usize),

            fn run(w: *const @This()) void {
                const chunk: usize = 64;
                while (true) {
                    const start = w.next_edge.fetchAdd(chunk, .monotonic);
                    if (start >= w.pairs.len) break;
                    const end = @min(start + chunk, w.pairs.len);
                    for (start..end) |idx| {
                        w.vertices[idx] = w.b.solveEdge(w.pairs[idx][0], w.pairs[idx][1]);
                    }
                }
            }
        };
        const work: EdgeWork = .{
            .b = &b,
            .pairs = b.edge_pairs.items,
            .vertices = vertices,
            .next_edge = &next_edge,
        };
        const spawned = try allocator.alloc(std.Thread, edge_workers - 1);
        defer allocator.free(spawned);
        var n_spawned: usize = 0;
        defer for (spawned[0..n_spawned]) |t| t.join();
        for (spawned) |*slot| {
            slot.* = std.Thread.spawn(.{}, EdgeWork.run, .{&work}) catch break;
            n_spawned += 1;
        }
        work.run();
        for (spawned[0..n_spawned]) |t| t.join();
        n_spawned = 0;
    }

    // Phase 2c: orient triangles outward in exact sequential order.
    const triangles = try allocator.alloc([3]u32, b.tri_specs.items.len);
    errdefer allocator.free(triangles);
    for (b.tri_specs.items, triangles) |spec, *tri| {
        const t = spec.t;
        const nrm = geom.cross(geom.sub(vertices[t[1]], vertices[t[0]]), geom.sub(vertices[t[2]], vertices[t[0]]));
        tri.* = if (geom.dot(nrm, spec.out) >= 0.0) t else .{ t[0], t[2], t[1] };
    }

    return .{
        .vertices = vertices,
        .triangles = triangles,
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

test "multithreaded mesh build is bit-identical to single-threaded" {
    const skeleton = @import("skeleton.zig");
    const allocator = std.testing.allocator;
    const centers = [_]Vec3{ .{ 0, 0, 0 }, .{ 2.8, 0, 0 }, .{ 1.4, 2.2, 0.5 } };
    const radii = [_]f64{ 1.7, 1.5, 1.6 };
    var sk = try skeleton.build(allocator, &centers, &radii, 1.4);
    defer sk.deinit(allocator);
    var fld = try Field.init(allocator, &sk);
    defer fld.deinit(allocator);

    var m1 = try buildWithOptions(allocator, &fld, 1.4, 0.25, .{ .threads = 1 });
    defer m1.deinit(allocator);
    var m4 = try buildWithOptions(allocator, &fld, 1.4, 0.25, .{ .threads = 4 });
    defer m4.deinit(allocator);

    try std.testing.expectEqual(m1.vertices.len, m4.vertices.len);
    try std.testing.expectEqual(m1.triangles.len, m4.triangles.len);
    for (m1.vertices, m4.vertices) |a, b| {
        try std.testing.expectEqual(a, b);
    }
    for (m1.triangles, m4.triangles) |a, b| {
        try std.testing.expectEqual(a, b);
    }
}

test "glTF 2.0 binary (.glb) export round-trips header, JSON, buffers, and normals" {
    const skeleton = @import("skeleton.zig");
    const allocator = std.testing.allocator;
    const centers = [_]Vec3{.{ 0, 0, 0 }};
    const radii = [_]f64{2.0};
    var sk = try skeleton.build(allocator, &centers, &radii, 1.4);
    defer sk.deinit(allocator);
    var fld = try Field.init(allocator, &sk);
    defer fld.deinit(allocator);
    var m = try build(allocator, &fld, 1.4, 0.35);
    defer m.deinit(allocator);

    try std.testing.expectEqual(Format.glb, formatOf("surface.glb"));
    try std.testing.expectEqual(Format.glb, formatOf("SURFACE.GLB"));
    try std.testing.expectEqual(Format.ply, formatOf("surface.ply"));
    try std.testing.expectEqual(Format.obj, formatOf("surface.obj"));

    var out: std.Io.Writer.Allocating = .init(allocator);
    defer out.deinit();
    try m.write(allocator, &out.writer, .glb);
    const bytes = out.written();

    // Verify 12-byte GLB header.
    try std.testing.expect(bytes.len >= 28);
    try std.testing.expectEqual(@as(u32, 0x46546C67), std.mem.readInt(u32, bytes[0..4], .little));
    try std.testing.expectEqual(@as(u32, 2), std.mem.readInt(u32, bytes[4..8], .little));
    try std.testing.expectEqual(@as(u32, @intCast(bytes.len)), std.mem.readInt(u32, bytes[8..12], .little));

    // Verify JSON chunk header and alignment.
    const json_len = std.mem.readInt(u32, bytes[12..16], .little);
    try std.testing.expectEqual(@as(u32, 0), json_len % 4);
    try std.testing.expectEqual(@as(u32, 0x4E4F534A), std.mem.readInt(u32, bytes[16..20], .little));
    const json_slice = bytes[20 .. 20 + json_len];
    var parsed = try std.json.parseFromSlice(std.json.Value, allocator, json_slice, .{});
    defer parsed.deinit();
    const root = parsed.value.object;
    try std.testing.expectEqualStrings("2.0", root.get("asset").?.object.get("version").?.string);
    const accessors = root.get("accessors").?.array.items;
    try std.testing.expectEqual(@as(usize, 3), accessors.len);
    try std.testing.expectEqual(@as(i64, @intCast(m.vertices.len)), accessors[0].object.get("count").?.integer);
    try std.testing.expectEqual(@as(i64, @intCast(m.vertices.len)), accessors[1].object.get("count").?.integer);
    try std.testing.expectEqual(@as(i64, @intCast(m.triangles.len * 3)), accessors[2].object.get("count").?.integer);

    // Verify BIN chunk header and decoded vertex/normal/index payloads.
    const bin_off: usize = 20 + json_len;
    const bin_len = std.mem.readInt(u32, bytes[bin_off..][0..4], .little);
    try std.testing.expectEqual(@as(u32, 0x004E4942), std.mem.readInt(u32, bytes[bin_off + 4 ..][0..4], .little));
    const expected_bin = m.vertices.len * 24 + m.triangles.len * 12;
    try std.testing.expectEqual(@as(usize, expected_bin), bin_len);
    const bin = bytes[bin_off + 8 .. bin_off + 8 + bin_len];

    // Check positions and outward unit normals on the radius-2 sphere.
    const pos_end = m.vertices.len * 12;
    for (m.vertices, 0..) |v, idx| {
        const px: f32 = @bitCast(std.mem.readInt(u32, bin[idx * 12 ..][0..4], .little));
        const py: f32 = @bitCast(std.mem.readInt(u32, bin[idx * 12 + 4 ..][0..4], .little));
        const pz: f32 = @bitCast(std.mem.readInt(u32, bin[idx * 12 + 8 ..][0..4], .little));
        try std.testing.expectApproxEqAbs(@as(f32, @floatCast(v[0])), px, 1e-6);
        try std.testing.expectApproxEqAbs(@as(f32, @floatCast(v[1])), py, 1e-6);
        try std.testing.expectApproxEqAbs(@as(f32, @floatCast(v[2])), pz, 1e-6);

        const nx: f32 = @bitCast(std.mem.readInt(u32, bin[pos_end + idx * 12 ..][0..4], .little));
        const ny: f32 = @bitCast(std.mem.readInt(u32, bin[pos_end + idx * 12 + 4 ..][0..4], .little));
        const nz: f32 = @bitCast(std.mem.readInt(u32, bin[pos_end + idx * 12 + 8 ..][0..4], .little));
        const nlen = @sqrt(nx * nx + ny * ny + nz * nz);
        try std.testing.expectApproxEqAbs(@as(f32, 1.0), nlen, 1e-5);
        // Outward normal on sphere centered at origin has positive dot with position.
        try std.testing.expect(px * nx + py * ny + pz * nz > 1.5);
    }
    const idx_off = m.vertices.len * 24;
    for (m.triangles, 0..) |t, ti| {
        for (0..3) |c| {
            const got = std.mem.readInt(u32, bin[idx_off + (ti * 3 + c) * 4 ..][0..4], .little);
            try std.testing.expectEqual(t[c], got);
        }
    }
}
