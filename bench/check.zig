//! Randomised validation of the SES measures.
//!
//! For random clusters of atoms it compares
//!   1. the default computation with `force_trim` (every toroidal and
//!      reentrant patch integrated with the exact t*): a certificate that
//!      wrongly calls a patch untrimmed shows up as a difference;
//!   2. the volume with a grid integration of the exact distance field,
//!      `volume {x : dist(x, F) >= p}`.
//!
//! zig build check -- [cases] [max_atoms] [grid_step]

const std = @import("std");
const zsurf = @import("zsurf");
const geom = zsurf.geom;
const Vec3 = geom.Vec3;

pub fn main(init: std.process.Init) !void {
    const gpa = init.gpa;
    const args = try init.minimal.args.toSlice(init.arena.allocator());
    const cases: usize = if (args.len > 1) try std.fmt.parseInt(usize, args[1], 10) else 50;
    const max_atoms: usize = if (args.len > 2) try std.fmt.parseInt(usize, args[2], 10) else 12;
    const h: f64 = if (args.len > 3) try std.fmt.parseFloat(f64, args[3]) else 0.05;
    // Spacing of the random cluster and largest probe.
    const dense = args.len > 4 and std.mem.eql(u8, args[4], "dense");

    var prng = std.Random.DefaultPrng.init(12345);
    const rand = prng.random();

    var worst_area: f64 = 0;
    var worst_vol: f64 = 0;
    var worst_grid: f64 = 0;
    var worst_naive: f64 = 0;
    for (0..cases) |case| {
        const n = 2 + rand.uintLessThan(usize, max_atoms - 1);
        const centers = try gpa.alloc(Vec3, n);
        defer gpa.free(centers);
        const radii = try gpa.alloc(f64, n);
        defer gpa.free(radii);
        // A loose random cluster: each atom near a previous one.
        centers[0] = .{ 0, 0, 0 };
        radii[0] = 1.2 + 0.8 * rand.float(f64);
        for (1..n) |i| {
            const prev = centers[rand.uintLessThan(usize, i)];
            const dirv = geom.normalize(.{ rand.floatNorm(f64), rand.floatNorm(f64), rand.floatNorm(f64) });
            const dd = if (dense) 2.4 + 1.4 * rand.float(f64) else 1.5 + 2.5 * rand.float(f64);
            centers[i] = geom.axpy(prev, dd, dirv);
            radii[i] = 1.2 + 0.8 * rand.float(f64);
        }
        const probe = if (dense) 1.0 + 1.5 * rand.float(f64) else 0.6 + 1.2 * rand.float(f64);

        var a = try zsurf.compute(gpa, centers, radii, probe, .{});
        defer a.deinit(gpa);
        var b = try zsurf.compute(gpa, centers, radii, probe, .{ .force_trim = true });
        defer b.deinit(gpa);
        var nv = try zsurf.compute(gpa, centers, radii, probe, .{ .naive = true });
        defer nv.deinit(gpa);
        const rn = @abs(a.area - nv.area) / a.area;
        worst_naive = @max(worst_naive, rn);

        // Grid volume of X from the exact distance field.
        var sk = try zsurf.skeleton.build(gpa, centers, radii, probe);
        defer sk.deinit(gpa);
        var fld = try zsurf.field.Field.init(gpa, &sk);
        defer fld.deinit(gpa);
        var lo: Vec3 = .{ std.math.inf(f64), std.math.inf(f64), std.math.inf(f64) };
        var hi: Vec3 = .{ -std.math.inf(f64), -std.math.inf(f64), -std.math.inf(f64) };
        for (centers, radii) |c, r| {
            for (0..3) |k| {
                lo[k] = @min(lo[k], c[k] - r);
                hi[k] = @max(hi[k], c[k] + r);
            }
        }
        var vol: f64 = 0;
        var x = if (h > 0) lo[0] + h / 2 else std.math.inf(f64);
        while (x < hi[0] + probe) : (x += h) {
            var y = lo[1] + h / 2;
            while (y < hi[1] + probe) : (y += h) {
                var z = lo[2] + h / 2;
                while (z < hi[2] + probe) : (z += h) {
                    if (fld.distanceCapped(.{ x, y, z }, probe) >= probe) vol += h * h * h;
                }
            }
        }

        const ra = @abs(a.area - b.area) / a.area;
        const rv = @abs(a.volume - b.volume) / a.volume;
        const rg = if (h > 0) @abs(a.volume - vol) / a.volume else 0;
        worst_area = @max(worst_area, ra);
        worst_vol = @max(worst_vol, rv);
        worst_grid = @max(worst_grid, rg);
        std.debug.print(
            "case {d:3} n={d:2} p={d:.2} area {d:.4} trim {d:.4} ({e:.1}) vol {d:.4} trim {d:.4} ({e:.1}) grid {d:.4} ({e:.1}) arcs {d}/{d} verts {d}/{d} spindle {d} naive {e:.1} fail {any}\n",
            .{ case, n, probe, a.area, b.area, ra, a.volume, b.volume, rv, vol, rg, a.counts.trimmed_arcs, a.counts.arcs, a.counts.trimmed_vertices, a.counts.vertices, a.counts.spindle_arcs, rn, a.counts.fail },
        );
    }
    std.debug.print("worst relative: area vs trim {e:.2}, volume vs trim {e:.2}, volume vs grid {e:.2}, naive vs trimmed area {e:.2}\n", .{ worst_area, worst_vol, worst_grid, worst_naive });
}
