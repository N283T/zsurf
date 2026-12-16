//! zsurf: molecular surfaces (solvent excluded surface, its area, volume
//! and mesh) for biomolecular structures, built on ztopo's dual complex.

/// Regular triangulation, alpha complex and union-of-balls measures.
pub const ztopo = @import("ztopo");

test {
    @import("std").testing.refAllDecls(@This());
}
