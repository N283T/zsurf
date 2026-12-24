const std = @import("std");

const version = "0.1.0";

pub fn build(b: *std.Build) void {
    const target = b.standardTargetOptions(.{});
    const optimize = b.standardOptimizeOption(.{});

    // The dual complex of the solvent accessible balls comes from ztopo's
    // regular triangulation and alpha complex.
    const ztopo = b.dependency("ztopo", .{
        .target = target,
        .optimize = optimize,
    }).module("ztopo");

    const mod = b.addModule("zsurf", .{
        .root_source_file = b.path("src/root.zig"),
        .target = target,
        .imports = &.{.{ .name = "ztopo", .module = ztopo }},
    });

    const options = b.addOptions();
    options.addOption([]const u8, "version", version);

    const exe = b.addExecutable(.{
        .name = "zsurf",
        .root_module = b.createModule(.{
            .root_source_file = b.path("src/main.zig"),
            .target = target,
            .optimize = optimize,
            .imports = &.{
                .{ .name = "zsurf", .module = mod },
                .{ .name = "build_options", .module = options.createModule() },
            },
        }),
    });
    b.installArtifact(exe);

    const run_step = b.step("run", "Run zsurf");
    const run_cmd = b.addRunArtifact(exe);
    run_cmd.step.dependOn(b.getInstallStep());
    run_cmd.addPassthruArgs();
    run_step.dependOn(&run_cmd.step);

    // Randomised validation against forced trimming and a grid volume;
    // always optimized unless -Doptimize says otherwise.
    const check_exe = b.addExecutable(.{
        .name = "zsurf-check",
        .root_module = b.createModule(.{
            .root_source_file = b.path("bench/check.zig"),
            .target = target,
            .optimize = if (optimize == .debug) .fast else optimize,
            .imports = &.{.{ .name = "zsurf", .module = mod }},
        }),
    });
    const check_step = b.step("check", "Randomised validation of the SES measures (args after --)");
    const check_cmd = b.addRunArtifact(check_exe);
    check_cmd.addPassthruArgs();
    check_step.dependOn(&check_cmd.step);

    const tests = b.addTest(.{ .root_module = mod });
    const exe_tests = b.addTest(.{ .root_module = exe.root_module });
    const test_step = b.step("test", "Run unit tests");
    test_step.dependOn(&b.addRunArtifact(tests).step);
    test_step.dependOn(&b.addRunArtifact(exe_tests).step);
}
