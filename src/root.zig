//! zsurf: molecular surfaces (solvent excluded surface, its area, volume
//! and mesh) for biomolecular structures, built on ztopo's dual complex.

/// Regular triangulation, alpha complex and union-of-balls measures.
pub const ztopo = @import("ztopo");
pub const geom = @import("geom.zig");
pub const skeleton = @import("skeleton.zig");
pub const field = @import("field.zig");
pub const ses = @import("ses.zig");
pub const mesh = @import("mesh.zig");

pub const compute = ses.compute;
pub const Result = ses.Result;
pub const Options = ses.Options;

test {
    @import("std").testing.refAllDecls(@This());
}
