const std = @import("std");
const build_options = @import("build_options");
const zsurf = @import("zsurf");
const ztopo = zsurf.ztopo;

const usage_text =
    \\zsurf {s} — solvent excluded surfaces of biomolecular structures
    \\
    \\USAGE:
    \\  zsurf [OPTIONS] <structure.pdb|structure.cif|structure.bcif[.gz]|atoms.xyzr>
    \\
    \\Writes a one-line TSV summary (header + values) to stdout: SES area
    \\(Angstrom^2) and enclosed volume (Angstrom^3), the SAS area and volume,
    \\the convex, toroidal and reentrant parts of the SES area, and how many
    \\patches needed numerical integration because probes overlap.
    \\
    \\OPTIONS:
    \\  -p, --probe R        Probe radius in Angstrom (default 1.4)
    \\      --per-atom FILE  Write per-atom SES areas as TSV
    \\      --mesh FILE      Write a triangle mesh of the SES (.ply, .obj, or .glb)
    \\      --mesh-step H    Mesh resolution in Angstrom (default 0.3)
    \\      --model N        Model to read (default 1)
    \\      --hydrogens      Keep hydrogen atoms
    \\      --no-hetatm      Drop HETATM records
    \\      --water          Keep water
    \\      --cell H         Quadrature cell on trimmed patches (default 0.2)
    \\  -t, --threads N      Worker threads for patch and mesh evaluation (default 0 = auto)
    \\      --force-trim     Integrate every patch numerically (check mode)
    \\      --naive          Skip trimming: overlapping-patch sum (comparison)
    \\      --reference-grid H  Print a grid volume and area of the SES to stderr
    \\  -h, --help           Show help
    \\  -V, --version        Show version
    \\
;

const Config = struct {
    probe: f64 = 1.4,
    per_atom: ?[]const u8 = null,
    mesh: ?[]const u8 = null,
    mesh_step: f64 = 0.3,
    input: ztopo.input.Options = .{},
    cell: f64 = 0.2,
    threads: usize = 0,
    force_trim: bool = false,
    naive: bool = false,
    reference_grid: ?f64 = null,
    path: ?[]const u8 = null,
};

fn fail(comptime fmt: []const u8, args: anytype) noreturn {
    std.debug.print("Error: " ++ fmt ++ "\n", args);
    std.process.exit(2);
}

fn parseArgs(args: []const []const u8) Config {
    var c: Config = .{};
    var i: usize = 1;
    while (i < args.len) : (i += 1) {
        const a = args[i];
        const S = struct {
            fn value(list: []const []const u8, idx: *usize, name: []const u8) []const u8 {
                idx.* += 1;
                if (idx.* >= list.len) fail("{s} needs a value", .{name});
                return list[idx.*];
            }
            fn float(list: []const []const u8, idx: *usize, name: []const u8) f64 {
                const v = value(list, idx, name);
                return std.fmt.parseFloat(f64, v) catch fail("{s}: not a number: {s}", .{ name, v });
            }
        };
        if (std.mem.eql(u8, a, "-h") or std.mem.eql(u8, a, "--help")) {
            std.debug.print(usage_text, .{build_options.version});
            std.process.exit(0);
        } else if (std.mem.eql(u8, a, "-V") or std.mem.eql(u8, a, "--version")) {
            var buf: [64]u8 = undefined;
            const s = std.fmt.bufPrint(&buf, "zsurf {s}\n", .{build_options.version}) catch unreachable;
            writeStdout(s);
            std.process.exit(0);
        } else if (std.mem.eql(u8, a, "-p") or std.mem.eql(u8, a, "--probe")) {
            c.probe = S.float(args, &i, a);
        } else if (std.mem.eql(u8, a, "--per-atom")) {
            c.per_atom = S.value(args, &i, a);
        } else if (std.mem.eql(u8, a, "--mesh")) {
            c.mesh = S.value(args, &i, a);
        } else if (std.mem.eql(u8, a, "--mesh-step")) {
            c.mesh_step = S.float(args, &i, a);
        } else if (std.mem.eql(u8, a, "--model")) {
            const v = S.value(args, &i, a);
            c.input.model = std.fmt.parseInt(u32, v, 10) catch fail("--model: not an integer: {s}", .{v});
        } else if (std.mem.eql(u8, a, "--hydrogens")) {
            c.input.include_hydrogens = true;
        } else if (std.mem.eql(u8, a, "--no-hetatm")) {
            c.input.include_hetatm = false;
        } else if (std.mem.eql(u8, a, "--water")) {
            c.input.include_water = true;
        } else if (std.mem.eql(u8, a, "--cell")) {
            c.cell = S.float(args, &i, a);
        } else if (std.mem.eql(u8, a, "-t") or std.mem.eql(u8, a, "--threads")) {
            const v = S.value(args, &i, a);
            c.threads = std.fmt.parseInt(usize, v, 10) catch fail("--threads: not a non-negative integer: {s}", .{v});
        } else if (std.mem.eql(u8, a, "--force-trim")) {
            c.force_trim = true;
        } else if (std.mem.eql(u8, a, "--naive")) {
            c.naive = true;
        } else if (std.mem.eql(u8, a, "--reference-grid")) {
            c.reference_grid = S.float(args, &i, a);
        } else if (a.len > 1 and a[0] == '-') {
            fail("unknown option {s} (see --help)", .{a});
        } else {
            if (c.path != null) fail("only one input file", .{});
            c.path = a;
        }
    }
    if (c.path == null) fail("no input file (see --help)", .{});
    if (!(c.probe > 0.0)) fail("--probe must be positive", .{});
    if (!(c.cell > 0.0)) fail("--cell must be positive", .{});
    if (!(c.mesh_step > 0.0)) fail("--mesh-step must be positive", .{});
    return c;
}

fn writeStdout(s: []const u8) void {
    const io = std.Io.Threaded.global_single_threaded.io();
    var buffer: [256]u8 = undefined;
    var w = std.Io.File.stdout().writer(io, &buffer);
    w.interface.writeAll(s) catch std.process.exit(1);
    w.interface.flush() catch std.process.exit(1);
}

const Loaded = struct {
    atoms: []ztopo.input.Atom,
    radii: []f64,
    unknown: usize,
};

fn load(allocator: std.mem.Allocator, io: std.Io, path: []const u8, options: ztopo.input.Options) !Loaded {
    if (std.mem.endsWith(u8, path, ".xyzr")) {
        const bytes = try std.Io.Dir.cwd().readFileAlloc(io, path, allocator, .unlimited);
        defer allocator.free(bytes);
        return parseXyzr(allocator, bytes);
    }
    var structure = try ztopo.input.readFile(allocator, io, path, options);
    errdefer structure.deinit(allocator);
    const radii = try allocator.alloc(f64, structure.atoms.len);
    var unknown: usize = 0;
    for (structure.atoms, radii) |a, *r| {
        const rad = ztopo.radii.vdwRadius(a.element);
        if (!rad.known) unknown += 1;
        r.* = rad.radius;
    }
    return .{ .atoms = structure.atoms, .radii = radii, .unknown = unknown };
}

fn parseXyzr(allocator: std.mem.Allocator, bytes: []const u8) !Loaded {
    var atoms: std.ArrayList(ztopo.input.Atom) = .empty;
    errdefer atoms.deinit(allocator);
    var radii: std.ArrayList(f64) = .empty;
    errdefer radii.deinit(allocator);
    var lines = std.mem.tokenizeAny(u8, bytes, "\r\n");
    while (lines.next()) |raw| {
        const line = if (std.mem.indexOfScalar(u8, raw, '#')) |h| raw[0..h] else raw;
        var fields = std.mem.tokenizeAny(u8, line, " \t,");
        var v: [4]f64 = undefined;
        var n: usize = 0;
        while (fields.next()) |f| : (n += 1) {
            if (n == 4) return error.InvalidXyzr;
            v[n] = std.fmt.parseFloat(f64, f) catch return error.InvalidXyzr;
        }
        if (n == 0) continue;
        if (n != 4 or v[3] < 0.0) return error.InvalidXyzr;
        const serial: u32 = @intCast(atoms.items.len + 1);
        try atoms.append(allocator, .{
            .pos = .{ v[0], v[1], v[2] },
            .element = "X ".*,
            .name = "P   ".*,
            .resname = "PT  ".*,
            .chain = "    ".*,
            .resseq = @intCast(serial),
            .icode = ' ',
            .altloc = ' ',
            .is_hetatm = true,
            .serial = serial,
            .index = serial - 1,
        });
        try radii.append(allocator, v[3]);
    }
    const owned = try atoms.toOwnedSlice(allocator);
    errdefer allocator.free(owned);
    return .{ .atoms = owned, .radii = try radii.toOwnedSlice(allocator), .unknown = 0 };
}

fn ms(t0: std.Io.Timestamp, t1: std.Io.Timestamp) f64 {
    return @as(f64, @floatFromInt(t0.durationTo(t1).nanoseconds)) / 1e6;
}

pub fn main(init: std.process.Init) !void {
    const arena = init.arena.allocator();
    const gpa = init.gpa;
    const io = init.io;
    const args = try init.minimal.args.toSlice(arena);
    if (args.len < 2) {
        std.debug.print(usage_text, .{build_options.version});
        return;
    }
    const cfg = parseArgs(args);
    const path = cfg.path.?;

    const loaded = load(arena, io, path, cfg.input) catch |err| fail("{s}: {s}", .{ path, @errorName(err) });
    if (loaded.unknown > 0) std.debug.print("Warning: {d} atoms of unknown element got radius {d:.2}\n", .{ loaded.unknown, ztopo.radii.default_radius });
    const centers = try arena.alloc(zsurf.geom.Vec3, loaded.atoms.len);
    for (loaded.atoms, centers) |a, *c| c.* = a.pos;

    const t0 = std.Io.Clock.awake.now(io);
    var res = zsurf.compute(gpa, centers, loaded.radii, cfg.probe, .{
        .cell = cfg.cell,
        .per_atom = cfg.per_atom != null,
        .force_trim = cfg.force_trim,
        .naive = cfg.naive,
        .threads = cfg.threads,
    }) catch |err| fail("{s}: {s}", .{ path, @errorName(err) });
    defer res.deinit(gpa);
    const t1 = std.Io.Clock.awake.now(io);

    var buffer: [16 * 1024]u8 = undefined;
    var stdout = std.Io.File.stdout().writerStreaming(io, &buffer);
    const w = &stdout.interface;
    try w.writeAll("file\tatoms\tprobe\tses_area\tses_volume\tsas_area\tsas_volume\tconvex_area\ttoroidal_area\treentrant_area\tarcs\tvertices\ttrimmed_arcs\ttrimmed_vertices\ttime_ms\n");
    try w.print("{s}\t{d}\t{d}\t{d:.4}\t{d:.4}\t{d:.4}\t{d:.4}\t{d:.4}\t{d:.4}\t{d:.4}\t{d}\t{d}\t{d}\t{d}\t{d:.1}\n", .{
        path,                    centers.len,                 cfg.probe,
        res.area,                res.volume,                  res.sas_area,
        res.sas_volume,          res.convex_area,             res.toroidal_area,
        res.reentrant_area,      res.counts.arcs,             res.counts.vertices,
        res.counts.trimmed_arcs, res.counts.trimmed_vertices, ms(t0, t1),
    });
    try w.flush();

    if (cfg.per_atom) |out_path| {
        const file = std.Io.Dir.cwd().createFile(io, out_path, .{}) catch |err| fail("{s}: {s}", .{ out_path, @errorName(err) });
        defer file.close(io);
        var fbuf: [64 * 1024]u8 = undefined;
        var fw = file.writerStreaming(io, &fbuf);
        const o = &fw.interface;
        try o.writeAll("index\tchain\tresname\tresseq\ticode\tatom\telement\tradius\tses_area\n");
        for (loaded.atoms, loaded.radii, res.atom_area, 0..) |a, r, area, k| {
            try o.print("{d}\t{s}\t{s}\t{d}\t{c}\t{s}\t{s}\t{d:.3}\t{d:.4}\n", .{
                k,
                std.mem.trimEnd(u8, &a.chain, " "),
                std.mem.trimEnd(u8, &a.resname, " "),
                a.resseq,
                a.icode,
                std.mem.trimEnd(u8, &a.name, " "),
                std.mem.trimEnd(u8, &a.element, " "),
                r,
                area,
            });
        }
        try o.flush();
    }

    if (cfg.reference_grid) |h| try referenceGrid(gpa, centers, loaded.radii, cfg.probe, h);

    if (cfg.mesh) |mesh_path| {
        var sk = try zsurf.skeleton.build(gpa, centers, loaded.radii, cfg.probe);
        defer sk.deinit(gpa);
        var fld = try zsurf.field.Field.init(gpa, &sk);
        defer fld.deinit(gpa);
        var m = try zsurf.mesh.buildWithOptions(gpa, &fld, cfg.probe, cfg.mesh_step, .{ .threads = cfg.threads });
        defer m.deinit(gpa);
        const file = std.Io.Dir.cwd().createFile(io, mesh_path, .{}) catch |err| fail("{s}: {s}", .{ mesh_path, @errorName(err) });
        defer file.close(io);
        var fbuf: [64 * 1024]u8 = undefined;
        var fw = file.writerStreaming(io, &fbuf);
        try m.write(gpa, &fw.interface, zsurf.mesh.formatOf(mesh_path));
        try fw.interface.flush();
        std.debug.print("mesh: {d} vertices, {d} triangles, area {d:.4}, volume {d:.4}\n", .{ m.vertices.len, m.triangles.len, m.area(), m.volume() });
    }
}

/// Diagnostic: volume of {dist(x, F) >= p} and the area of its boundary
/// from the shell |dist(x, F) - p| < h (coarea formula), on a grid of step h
/// using the exact distance field. Written to stderr.
fn referenceGrid(gpa: std.mem.Allocator, centers: []const zsurf.geom.Vec3, radii: []const f64, probe: f64, h: f64) !void {
    var sk = try zsurf.skeleton.build(gpa, centers, radii, probe);
    defer sk.deinit(gpa);
    var fld = try zsurf.field.Field.init(gpa, &sk);
    defer fld.deinit(gpa);
    var lo: zsurf.geom.Vec3 = .{ std.math.inf(f64), std.math.inf(f64), std.math.inf(f64) };
    var hi: zsurf.geom.Vec3 = .{ -std.math.inf(f64), -std.math.inf(f64), -std.math.inf(f64) };
    for (centers, radii) |c, r| {
        for (0..3) |k| {
            lo[k] = @min(lo[k], c[k] - r - 0.1);
            hi[k] = @max(hi[k], c[k] + r + 0.1);
        }
    }
    var vol: f64 = 0;
    var shell: f64 = 0;
    const cell = h * h * h;
    var x = lo[0] + h / 2;
    while (x < hi[0]) : (x += h) {
        var y = lo[1] + h / 2;
        while (y < hi[1]) : (y += h) {
            var z = lo[2] + h / 2;
            while (z < hi[2]) : (z += h) {
                const d = fld.distanceCapped(.{ x, y, z }, probe + 2.0 * h);
                if (d >= probe) vol += cell;
                if (@abs(d - probe) < h) shell += cell;
            }
        }
    }
    std.debug.print("reference grid h={d}: volume {d:.4} area {d:.4}\n", .{ h, vol, shell / (2.0 * h) });
}
