const std = @import("std");
const types = @import("types.zig");
const test_points = @import("test_points.zig");
const neighbor_list = @import("neighbor_list.zig");
const bitmask_lut = @import("bitmask_lut.zig");
const shrake_rupley_sandwich = @import("shrake_rupley_sandwich.zig");
const thread_pool = @import("thread_pool.zig");
const test_support = @import("test_support.zig");

const Vec3 = types.Vec3;
const Vec3Gen = types.Vec3Gen;
const NeighborList = neighbor_list.NeighborList;
const NeighborListGen = neighbor_list.NeighborListGen;
const AtomInput = types.AtomInput;
const SasaResult = types.SasaResult;
const SasaResultGen = types.SasaResultGen;
const Config = types.Config;
const ConfigGen = types.ConfigGen;
const BitmaskLut = bitmask_lut.BitmaskLut;
const BitmaskLutGen = bitmask_lut.BitmaskLutGen;
const Allocator = std.mem.Allocator;

/// Conservative default coefficient for experimental bitmask bias correction.
pub const default_bitmask_correction_coeff: f64 = 0.020;

/// Generic correction configuration for bitmask exposed-fraction adjustment.
pub fn BitmaskCorrectionGen(comptime T: type) type {
    return struct {
        enabled: bool = false,
        coeff: T = @as(T, @floatCast(default_bitmask_correction_coeff)),
    };
}

/// Apply the experimental exposed-fraction correction term.
///
/// The term is zero for fully buried (0) and fully exposed (1) atoms and peaks
/// for boundary atoms where LUT quantization is expected to over-occlude.
pub fn applyBitmaskCorrection(comptime T: type, fraction: T, coeff: T) T {
    const corrected = fraction + coeff * fraction * (1.0 - fraction);
    return @min(@as(T, 1.0), @max(@as(T, 0.0), corrected));
}

/// Calculate SASA for a single atom using bitmask-based occlusion.
///
/// Instead of checking every test point against every neighbor, this approach:
/// 1. Initializes a visibility bitmask with all test points marked as exposed
/// 2. For each neighbor, looks up a precomputed occlusion mask and applies it
/// 3. Counts remaining exposed points via popcount
///
/// This eliminates the O(n_points) inner loop, replacing it with O(words) bitwise ops.
/// O(1) octahedral direction bin (standalone, no struct needed).
fn octaDirBinScalar(comptime T: type, x: T, y: T, z: T, resolution: usize) usize {
    const inv_l1 = 1.0 / (@abs(x) + @abs(y) + @abs(z));
    var px = x * inv_l1;
    var py = y * inv_l1;
    const pz = z * inv_l1;

    if (pz < 0.0) {
        const px_sign: T = if (px >= 0.0) 1.0 else -1.0;
        const py_sign: T = if (py >= 0.0) 1.0 else -1.0;
        const px_abs = @abs(px);
        const py_abs = @abs(py);
        px = (1.0 - py_abs) * px_sign;
        py = (1.0 - px_abs) * py_sign;
    }

    const res_f: T = @floatFromInt(resolution);
    const fx = (px + 1.0) * 0.5 * res_f;
    const fy = (py + 1.0) * 0.5 * res_f;
    const ix: usize = @intFromFloat(@min(@max(fx, 0.0), res_f - 1.0));
    const iy: usize = @intFromFloat(@min(@max(fy, 0.0), res_f - 1.0));
    return iy * resolution + ix;
}

/// O(1) angle bin from cosine (standalone, no struct needed).
fn angleBinFromCosScalar(comptime T: type, cos_value: T) usize {
    const normalized = (cos_value + 1.0) * 0.5;
    const clamped = @max(@as(T, 0.0), @min(@as(T, 1.0), normalized));
    const bin_f = clamped * 255.0;
    const bin_rounded = @round(bin_f);
    return @intFromFloat(@max(@as(T, 0.0), @min(@as(T, 255.0), bin_rounded)));
}

/// Branchless octahedral direction bin for a batch of 4 direction vectors.
/// Uses @select instead of if/else for hemisphere fold — maps to blendv (x86) or bsl (NEON).
fn octaDirBinBranchless(comptime T: type, nx: @Vector(4, T), ny: @Vector(4, T), nz: @Vector(4, T), resolution: usize) [4]usize {
    const V4 = @Vector(4, T);
    const ones: V4 = @splat(1.0);
    const zeros: V4 = @splat(0.0);
    const neg_ones: V4 = @splat(-1.0);
    const half: V4 = @splat(0.5);

    const abs_x = @abs(nx);
    const abs_y = @abs(ny);
    const abs_z = @abs(nz);
    const inv_l1 = ones / (abs_x + abs_y + abs_z);
    const px_orig = nx * inv_l1;
    const py_orig = ny * inv_l1;
    const pz = nz * inv_l1;

    // Branchless hemisphere fold for pz < 0
    const neg_z = pz < zeros;
    const px_sign: V4 = @select(T, px_orig >= zeros, ones, neg_ones);
    const py_sign: V4 = @select(T, py_orig >= zeros, ones, neg_ones);
    const folded_px = (ones - @abs(py_orig)) * px_sign;
    const folded_py = (ones - @abs(px_orig)) * py_sign;
    const px = @select(T, neg_z, folded_px, px_orig);
    const py = @select(T, neg_z, folded_py, py_orig);

    // Grid coordinates to bin indices
    const res_f: V4 = @splat(@as(T, @floatFromInt(resolution)));
    const res_m1 = res_f - ones;
    const clamped_fx = @min(@max((px + ones) * half * res_f, zeros), res_m1);
    const clamped_fy = @min(@max((py + ones) * half * res_f, zeros), res_m1);

    var result: [4]usize = undefined;
    inline for (0..4) |i| {
        result[i] = @as(usize, @intFromFloat(clamped_fx[i])) + @as(usize, @intFromFloat(clamped_fy[i])) * resolution;
    }
    return result;
}

/// Batch angle bin computation for 4 cosine values.
fn angleBinFromCosBatch(comptime T: type, cos_vals: @Vector(4, T)) [4]usize {
    const V4 = @Vector(4, T);
    const ones: V4 = @splat(1.0);
    const zeros: V4 = @splat(0.0);
    const max_bin: V4 = @splat(255.0);

    const clamped = @max(zeros, @min(ones, (cos_vals + ones) * @as(V4, @splat(@as(T, 0.5)))));
    const rounded = @round(clamped * max_bin);
    const final_bins = @max(zeros, @min(max_bin, rounded));

    var result: [4]usize = undefined;
    inline for (0..4) |i| {
        result[i] = @intFromFloat(final_bins[i]);
    }
    return result;
}

fn atomSasaBitmask(
    atom_idx: usize,
    positions: []const Vec3,
    radii_with_probe_sq: []const f64,
    atom_radius_probe: f64,
    neighbors: []const u32,
    lut: *const BitmaskLut,
) f64 {
    const words = lut.words;

    if (neighbors.len == 0) {
        return 4.0 * std.math.pi * atom_radius_probe * atom_radius_probe;
    }

    const atom_pos = positions[atom_idx];
    const r_i = atom_radius_probe;
    const r_i_sq = r_i * r_i;
    const two_r_i = 2.0 * r_i;
    const dir_resolution = BitmaskLut.dir_resolution;
    const angle_bins_c = BitmaskLut.angle_bins;

    var visibility: [bitmask_lut.max_words]u64 = @splat(std.math.maxInt(u64));
    visibility[words - 1] &= lut.last_word_mask;

    // SIMD 4-neighbor batching
    const batch_size = 4;
    const V4 = @Vector(batch_size, f64);
    const cx_splat: V4 = @splat(atom_pos.x);
    const cy_splat: V4 = @splat(atom_pos.y);
    const cz_splat: V4 = @splat(atom_pos.z);
    const r_i_sq_splat: V4 = @splat(r_i_sq);
    const inv_two_r_splat: V4 = @splat(@as(f64, 1.0) / two_r_i);
    const ones_v: V4 = @splat(@as(f64, 1.0));
    const neg_ones_v: V4 = @splat(@as(f64, -1.0));

    var idx: usize = 0;

    while (idx + batch_size <= neighbors.len) : (idx += batch_size) {
        var nbr_x: [batch_size]f64 = undefined;
        var nbr_y: [batch_size]f64 = undefined;
        var nbr_z: [batch_size]f64 = undefined;
        var nbr_rsq: [batch_size]f64 = undefined;
        inline for (0..batch_size) |b| {
            const j = neighbors[idx + b];
            nbr_x[b] = positions[j].x;
            nbr_y[b] = positions[j].y;
            nbr_z[b] = positions[j].z;
            nbr_rsq[b] = radii_with_probe_sq[j];
        }

        const vx: V4 = @as(V4, nbr_x) - cx_splat;
        const vy: V4 = @as(V4, nbr_y) - cy_splat;
        const vz: V4 = @as(V4, nbr_z) - cz_splat;
        const dist_sq = vx * vx + vy * vy + vz * vz;
        // Clamp dist_sq to avoid division by zero for coincident atoms.
        // IEEE 754 NaN from 0/0 would cause UB in @intFromFloat later.
        const epsilon_splat: V4 = @splat(@as(f64, 1e-20));
        const safe_dist_sq = @max(dist_sq, epsilon_splat);
        const inv_dist = ones_v / @sqrt(safe_dist_sq);
        const cos_threshold = (r_i_sq_splat + dist_sq - @as(V4, nbr_rsq)) * inv_two_r_splat * inv_dist;

        if (@reduce(.Or, cos_threshold <= neg_ones_v)) return 0.0;

        const valid = cos_threshold < ones_v;
        if (@reduce(.Or, valid)) {
            const nx = vx * inv_dist;
            const ny = vy * inv_dist;
            const nz = vz * inv_dist;
            const dir_indices = octaDirBinBranchless(f64, nx, ny, nz, dir_resolution);
            const angle_indices = angleBinFromCosBatch(f64, cos_threshold);

            var combined: [bitmask_lut.max_words]u64 = @splat(0);
            inline for (0..batch_size) |b| {
                if (valid[b]) {
                    const offset = (dir_indices[b] * angle_bins_c + angle_indices[b]) * words;
                    for (0..words) |w| {
                        combined[w] |= lut.masks[offset + w];
                    }
                }
            }

            var any_visible: u64 = 0;
            for (0..words) |w| {
                visibility[w] &= ~combined[w];
                any_visible |= visibility[w];
            }
            if (any_visible == 0) return 0.0;
        }
    }

    // Scalar tail for remaining < 4 neighbors
    while (idx < neighbors.len) : (idx += 1) {
        const j = neighbors[idx];
        const dx = positions[j].x - atom_pos.x;
        const dy = positions[j].y - atom_pos.y;
        const dz = positions[j].z - atom_pos.z;
        const dist_sq = dx * dx + dy * dy + dz * dz;
        const dist = @sqrt(dist_sq);

        if (dist < 1e-10) continue;

        const r_j_sq = radii_with_probe_sq[j];
        const cos_threshold = (r_i_sq + dist_sq - r_j_sq) / (two_r_i * dist);

        if (cos_threshold >= 1.0) continue;
        if (cos_threshold <= -1.0) return 0.0;

        const inv_dist = 1.0 / dist;
        const dir_idx = octaDirBinScalar(f64, dx * inv_dist, dy * inv_dist, dz * inv_dist, dir_resolution);
        const angle_idx = angleBinFromCosScalar(f64, cos_threshold);
        const mask_offset = (dir_idx * angle_bins_c + angle_idx) * words;

        var combined: u64 = 0;
        for (0..words) |w| {
            visibility[w] &= ~lut.masks[mask_offset + w];
            combined |= visibility[w];
        }
        if (combined == 0) return 0.0;
    }

    var exposed: u32 = 0;
    for (0..words) |w| {
        exposed += @popCount(visibility[w]);
    }

    const surface_area = 4.0 * std.math.pi * r_i * r_i;
    const exposed_fraction = @as(f64, @floatFromInt(exposed)) / @as(f64, @floatFromInt(lut.n_points));
    return surface_area * exposed_fraction;
}

/// Calculate SASA for all atoms using bitmask-optimized Shrake-Rupley (single-threaded).
pub fn calculateSasa(
    allocator: Allocator,
    input: AtomInput,
    config: Config,
) !SasaResult {
    const n_atoms = input.atomCount();
    if (n_atoms == 0) return error.NoAtoms;
    if (!bitmask_lut.isSupportedNPoints(config.n_points)) return error.UnsupportedNPoints;

    // Build bitmask LUT
    var lut = try BitmaskLut.init(allocator, config.n_points);
    defer lut.deinit();

    // Convert input to Vec3 positions
    const positions = try allocator.alloc(Vec3, n_atoms);
    defer allocator.free(positions);

    for (0..n_atoms) |i| {
        positions[i] = Vec3{
            .x = input.x[i],
            .y = input.y[i],
            .z = input.z[i],
        };
    }

    // Build neighbor list
    var neighbor_list_data = try NeighborList.init(allocator, positions, input.r, config.probe_radius);
    defer neighbor_list_data.deinit();

    // Pre-compute (r[j] + probe_radius)² for each atom
    const radii_with_probe_sq = try allocator.alloc(f64, n_atoms);
    defer allocator.free(radii_with_probe_sq);

    for (0..n_atoms) |i| {
        const r_probe = input.r[i] + config.probe_radius;
        radii_with_probe_sq[i] = r_probe * r_probe;
    }

    // Allocate result arrays
    const atom_areas = try allocator.alloc(f64, n_atoms);
    errdefer allocator.free(atom_areas);

    // Calculate SASA for each atom
    var total_area: f64 = 0.0;
    for (0..n_atoms) |i| {
        const atom_radius_probe = input.r[i] + config.probe_radius;
        const neighbors = neighbor_list_data.getNeighbors(i);
        const area = atomSasaBitmask(
            i,
            positions,
            radii_with_probe_sq,
            atom_radius_probe,
            neighbors,
            &lut,
        );
        atom_areas[i] = area;
        total_area += area;
    }

    return SasaResult{
        .total_area = total_area,
        .atom_areas = atom_areas,
        .allocator = allocator,
    };
}

/// Context for parallel bitmask SASA calculation workers.
const ParallelContext = struct {
    positions: []const Vec3,
    radii: []const f64,
    radii_with_probe_sq: []const f64,
    neighbor_list_data: *const NeighborList,
    probe_radius: f64,
    atom_areas: []f64,
    lut: *const BitmaskLut,
};

/// Worker function for parallel bitmask SASA calculation.
fn parallelSasaWorker(ctx: ParallelContext, chunk_start: usize, chunk_end: usize) f64 {
    var chunk_total: f64 = 0.0;

    for (chunk_start..chunk_end) |i| {
        const atom_radius_probe = ctx.radii[i] + ctx.probe_radius;
        const neighbors = ctx.neighbor_list_data.getNeighbors(i);
        const area = atomSasaBitmask(
            i,
            ctx.positions,
            ctx.radii_with_probe_sq,
            atom_radius_probe,
            neighbors,
            ctx.lut,
        );
        ctx.atom_areas[i] = area;
        chunk_total += area;
    }

    return chunk_total;
}

/// Reduce function to sum all chunk totals.
fn sumReducer(results: []const f64) f64 {
    var total: f64 = 0.0;
    for (results) |r| {
        total += r;
    }
    return total;
}

/// Calculate SASA for all atoms using bitmask-optimized Shrake-Rupley (parallel).
pub fn calculateSasaParallel(
    allocator: Allocator,
    input: AtomInput,
    config: Config,
    n_threads: usize,
) !SasaResult {
    const n_atoms = input.atomCount();
    if (n_atoms == 0) return error.NoAtoms;
    if (!bitmask_lut.isSupportedNPoints(config.n_points)) return error.UnsupportedNPoints;

    const actual_threads = if (n_threads == 0)
        try std.Thread.getCpuCount()
    else
        n_threads;

    // Build bitmask LUT
    var lut = try BitmaskLut.init(allocator, config.n_points);
    defer lut.deinit();

    // Convert input to Vec3 positions
    const positions = try allocator.alloc(Vec3, n_atoms);
    defer allocator.free(positions);

    for (0..n_atoms) |i| {
        positions[i] = Vec3{
            .x = input.x[i],
            .y = input.y[i],
            .z = input.z[i],
        };
    }

    // Build neighbor list
    var neighbor_list_data = try NeighborList.initParallel(allocator, positions, input.r, config.probe_radius, actual_threads);
    defer neighbor_list_data.deinit();

    // Pre-compute (r[j] + probe_radius)² for each atom
    const radii_with_probe_sq = try allocator.alloc(f64, n_atoms);
    defer allocator.free(radii_with_probe_sq);

    for (0..n_atoms) |i| {
        const r_probe = input.r[i] + config.probe_radius;
        radii_with_probe_sq[i] = r_probe * r_probe;
    }

    // Allocate result arrays
    const atom_areas = try allocator.alloc(f64, n_atoms);
    errdefer allocator.free(atom_areas);

    // Create parallel context
    const ctx = ParallelContext{
        .positions = positions,
        .radii = input.r,
        .radii_with_probe_sq = radii_with_probe_sq,
        .neighbor_list_data = &neighbor_list_data,
        .probe_radius = config.probe_radius,
        .atom_areas = atom_areas,
        .lut = &lut,
    };

    const chunk_size = @max(64, n_atoms / (actual_threads * 4));

    const total_area = try thread_pool.parallelFor(
        ParallelContext,
        f64,
        allocator,
        actual_threads,
        parallelSasaWorker,
        ctx,
        n_atoms,
        chunk_size,
        sumReducer,
    );

    return SasaResult{
        .total_area = total_area,
        .atom_areas = atom_areas,
        .allocator = allocator,
    };
}

// =============================================================================
// Generic f32/f64 implementations
// =============================================================================

/// Generic bitmask Shrake-Rupley implementation supporting both f32 and f64.
pub fn ShrakeRupleyBitmaskGen(comptime T: type) type {
    const Vec = types.Vec3Gen(T);
    const Result = SasaResultGen(T);
    const Cfg = ConfigGen(T);
    const NList = NeighborListGen(T);
    const Lut = BitmaskLutGen(T);
    const Correction = BitmaskCorrectionGen(T);
    const Atoms = types.AtomsGen(T);
    const AtomsBuffer = types.AtomsBufferGen(T);

    return struct {
        const Self = @This();

        pub const AdaptiveConfig = struct {
            coarse_points: u32,
            fine_points: u32,
            low: T,
            high: T,

            fn validate(self: AdaptiveConfig) !void {
                if (!bitmask_lut.isSupportedNPoints(self.coarse_points)) return error.UnsupportedNPoints;
                if (!bitmask_lut.isSupportedNPoints(self.fine_points)) return error.UnsupportedNPoints;
                if (!std.math.isFinite(self.low) or !std.math.isFinite(self.high)) return error.InvalidAdaptiveThreshold;
                if (self.low < 0.0 or self.low > 1.0 or self.high < 0.0 or self.high > 1.0) return error.InvalidAdaptiveThreshold;
                if (self.low > self.high) return error.InvalidAdaptiveThreshold;
            }
        };

        const AtomBitmaskResult = struct {
            area: T,
            exposed_fraction: T,
        };

        /// Calculate SASA for a single atom using bitmask occlusion.
        fn atomSasaBitmask(
            atom_idx: usize,
            positions: []const Vec,
            radii_with_probe_sq: []const T,
            atom_radius_probe: T,
            neighbors: []const u32,
            lut: *const Lut,
        ) T {
            return Self.atomSasaBitmaskWithCorrection(
                atom_idx,
                positions,
                radii_with_probe_sq,
                atom_radius_probe,
                neighbors,
                lut,
                .{},
            );
        }

        fn atomSasaBitmaskWithCorrection(
            atom_idx: usize,
            positions: []const Vec,
            radii_with_probe_sq: []const T,
            atom_radius_probe: T,
            neighbors: []const u32,
            lut: *const Lut,
            correction: Correction,
        ) T {
            const words = lut.words;

            if (neighbors.len == 0) {
                return 4.0 * std.math.pi * atom_radius_probe * atom_radius_probe;
            }

            const r_i = atom_radius_probe;
            const r_i_sq = r_i * r_i;
            const two_r_i = 2.0 * r_i;
            const atom_pos = positions[atom_idx];
            const dir_resolution = Lut.dir_resolution;
            const angle_bins_val = Lut.angle_bins;

            var visibility: [bitmask_lut.max_words]u64 = @splat(std.math.maxInt(u64));
            visibility[words - 1] &= lut.last_word_mask;

            // SIMD 4-neighbor batching
            const batch_size = 4;
            const V4 = @Vector(batch_size, T);
            const cx_splat: V4 = @splat(atom_pos.x);
            const cy_splat: V4 = @splat(atom_pos.y);
            const cz_splat: V4 = @splat(atom_pos.z);
            const r_i_sq_splat: V4 = @splat(r_i_sq);
            const inv_two_r_splat: V4 = @splat(@as(T, 1.0) / two_r_i);
            const ones_v: V4 = @splat(@as(T, 1.0));
            const neg_ones_v: V4 = @splat(@as(T, -1.0));

            var idx: usize = 0;

            while (idx + batch_size <= neighbors.len) : (idx += batch_size) {
                var nbr_x: [batch_size]T = undefined;
                var nbr_y: [batch_size]T = undefined;
                var nbr_z: [batch_size]T = undefined;
                var nbr_rsq: [batch_size]T = undefined;
                inline for (0..batch_size) |b| {
                    const j = neighbors[idx + b];
                    nbr_x[b] = positions[j].x;
                    nbr_y[b] = positions[j].y;
                    nbr_z[b] = positions[j].z;
                    nbr_rsq[b] = radii_with_probe_sq[j];
                }

                const vx: V4 = @as(V4, nbr_x) - cx_splat;
                const vy: V4 = @as(V4, nbr_y) - cy_splat;
                const vz: V4 = @as(V4, nbr_z) - cz_splat;
                const dist_sq = vx * vx + vy * vy + vz * vz;
                // Clamp dist_sq to avoid division by zero for coincident atoms.
                const epsilon_splat: V4 = @splat(@as(T, 1e-20));
                const safe_dist_sq = @max(dist_sq, epsilon_splat);
                const inv_dist = ones_v / @sqrt(safe_dist_sq);
                const cos_threshold = (r_i_sq_splat + dist_sq - @as(V4, nbr_rsq)) * inv_two_r_splat * inv_dist;

                if (@reduce(.Or, cos_threshold <= neg_ones_v)) return 0.0;

                const valid = cos_threshold < ones_v;
                if (@reduce(.Or, valid)) {
                    const nx = vx * inv_dist;
                    const ny = vy * inv_dist;
                    const nz = vz * inv_dist;
                    const dir_indices = octaDirBinBranchless(T, nx, ny, nz, dir_resolution);
                    const angle_indices = angleBinFromCosBatch(T, cos_threshold);

                    var combined: [bitmask_lut.max_words]u64 = @splat(0);
                    inline for (0..batch_size) |b| {
                        if (valid[b]) {
                            const offset = (dir_indices[b] * angle_bins_val + angle_indices[b]) * words;
                            for (0..words) |w| {
                                combined[w] |= lut.masks[offset + w];
                            }
                        }
                    }

                    var any_visible: u64 = 0;
                    for (0..words) |w| {
                        visibility[w] &= ~combined[w];
                        any_visible |= visibility[w];
                    }
                    if (any_visible == 0) return 0.0;
                }
            }

            // Scalar tail for remaining < 4 neighbors
            while (idx < neighbors.len) : (idx += 1) {
                const j = neighbors[idx];
                const dx = positions[j].x - atom_pos.x;
                const dy = positions[j].y - atom_pos.y;
                const dz = positions[j].z - atom_pos.z;
                const dist_sq = dx * dx + dy * dy + dz * dz;
                const dist = @sqrt(dist_sq);

                if (dist < 1e-10) continue;

                const r_j_sq = radii_with_probe_sq[j];
                const cos_threshold = (r_i_sq + dist_sq - r_j_sq) / (two_r_i * dist);

                if (cos_threshold >= 1.0) continue;
                if (cos_threshold <= -1.0) return 0.0;

                const inv_dist: T = 1.0 / dist;
                const dir_idx = octaDirBinScalar(T, dx * inv_dist, dy * inv_dist, dz * inv_dist, dir_resolution);
                const angle_idx = angleBinFromCosScalar(T, cos_threshold);
                const mask_offset = (dir_idx * angle_bins_val + angle_idx) * words;

                var combined: u64 = 0;
                for (0..words) |w| {
                    visibility[w] &= ~lut.masks[mask_offset + w];
                    combined |= visibility[w];
                }
                if (combined == 0) return 0.0;
            }

            var exposed: u32 = 0;
            for (0..words) |w| {
                exposed += @popCount(visibility[w]);
            }

            const surface_area = 4.0 * std.math.pi * r_i * r_i;
            const raw_exposed_fraction = @as(T, @floatFromInt(exposed)) / @as(T, @floatFromInt(lut.n_points));
            const exposed_fraction = if (correction.enabled)
                applyBitmaskCorrection(T, raw_exposed_fraction, correction.coeff)
            else
                raw_exposed_fraction;
            return surface_area * exposed_fraction;
        }

        fn atomSasaBitmaskWithFraction(
            atom_idx: usize,
            positions: []const Vec,
            radii_with_probe_sq: []const T,
            atom_radius_probe: T,
            neighbors: []const u32,
            lut: *const Lut,
        ) AtomBitmaskResult {
            const area = Self.atomSasaBitmask(
                atom_idx,
                positions,
                radii_with_probe_sq,
                atom_radius_probe,
                neighbors,
                lut,
            );
            const surface_area = 4.0 * std.math.pi * atom_radius_probe * atom_radius_probe;
            const exposed_fraction = if (surface_area > 0.0) area / surface_area else 0.0;
            return .{ .area = area, .exposed_fraction = exposed_fraction };
        }

        pub const ParallelContext = struct {
            positions: []const Vec,
            radii: []const T,
            radii_with_probe_sq: []const T,
            neighbor_list_data: *const NList,
            probe_radius: T,
            atom_areas: []T,
            lut: *const Lut,
            correction: Correction = .{},
        };

        fn parallelSasaWorker(ctx: Self.ParallelContext, chunk_start: usize, chunk_end: usize) f64 {
            var chunk_total: f64 = 0.0;

            for (chunk_start..chunk_end) |i| {
                const atom_radius_probe = ctx.radii[i] + ctx.probe_radius;
                const neighbors = ctx.neighbor_list_data.getNeighbors(i);
                const area = Self.atomSasaBitmaskWithCorrection(
                    i,
                    ctx.positions,
                    ctx.radii_with_probe_sq,
                    atom_radius_probe,
                    neighbors,
                    ctx.lut,
                    ctx.correction,
                );
                ctx.atom_areas[i] = area;
                chunk_total += area;
            }

            return chunk_total;
        }

        pub const AdaptiveParallelContext = struct {
            positions: []const Vec,
            radii: []const T,
            radii_with_probe_sq: []const T,
            neighbor_list_data: *const NList,
            probe_radius: T,
            atom_areas: []T,
            adaptive: AdaptiveConfig,
            coarse_lut: *const Lut,
            fine_lut: *const Lut,
        };

        fn parallelAdaptiveSasaWorker(ctx: Self.AdaptiveParallelContext, chunk_start: usize, chunk_end: usize) f64 {
            var chunk_total: f64 = 0.0;

            for (chunk_start..chunk_end) |i| {
                const atom_radius_probe = ctx.radii[i] + ctx.probe_radius;
                const neighbors = ctx.neighbor_list_data.getNeighbors(i);
                const coarse = Self.atomSasaBitmaskWithFraction(
                    i,
                    ctx.positions,
                    ctx.radii_with_probe_sq,
                    atom_radius_probe,
                    neighbors,
                    ctx.coarse_lut,
                );
                const area = if (coarse.exposed_fraction <= ctx.adaptive.low or coarse.exposed_fraction >= ctx.adaptive.high)
                    coarse.area
                else
                    Self.atomSasaBitmask(
                        i,
                        ctx.positions,
                        ctx.radii_with_probe_sq,
                        atom_radius_probe,
                        neighbors,
                        ctx.fine_lut,
                    );
                ctx.atom_areas[i] = area;
                chunk_total += area;
            }

            return chunk_total;
        }

        /// Reduce function to sum all chunk totals (in f64, see `SasaResultGen.total_area`).
        fn sumReducer(results: []const f64) f64 {
            var total: f64 = 0.0;
            for (results) |r| {
                total += r;
            }
            return total;
        }

        /// Calculate SASA (single-threaded, generic precision).
        pub fn calculateSasa(
            allocator: Allocator,
            input: AtomInput,
            config: Cfg,
        ) !Result {
            const n_atoms = input.atomCount();
            if (n_atoms == 0) return error.NoAtoms;
            if (!bitmask_lut.isSupportedNPoints(config.n_points)) return error.UnsupportedNPoints;

            var lut = try Lut.init(allocator, config.n_points);
            defer lut.deinit();
            var buffer = try AtomsBuffer.fromInput(allocator, input);
            defer buffer.deinit();
            return calculateSasaCore(allocator, buffer.atoms(), config, &lut);
        }

        /// Calculate SASA with optional experimental bitmask bias correction.
        pub fn calculateSasaWithCorrection(
            allocator: Allocator,
            input: AtomInput,
            config: Cfg,
            correction: Correction,
        ) !Result {
            const n_atoms = input.atomCount();
            if (n_atoms == 0) return error.NoAtoms;
            if (!bitmask_lut.isSupportedNPoints(config.n_points)) return error.UnsupportedNPoints;

            var lut = try Lut.init(allocator, config.n_points);
            defer lut.deinit();
            var buffer = try AtomsBuffer.fromInput(allocator, input);
            defer buffer.deinit();
            return calculateSasaCoreWithCorrection(allocator, buffer.atoms(), config, &lut, correction);
        }

        /// Calculate SASA with a pre-built LUT (single-threaded, generic precision).
        /// Use this in batch mode to avoid rebuilding the LUT per file.
        /// Caller must ensure lut was built with config.n_points.
        pub fn calculateSasaWithLut(
            allocator: Allocator,
            input: AtomInput,
            config: Cfg,
            lut: *const Lut,
        ) !Result {
            const n_atoms = input.atomCount();
            if (n_atoms == 0) return error.NoAtoms;
            std.debug.assert(config.n_points == lut.n_points);
            var buffer = try AtomsBuffer.fromInput(allocator, input);
            defer buffer.deinit();
            return calculateSasaCore(allocator, buffer.atoms(), config, lut);
        }

        /// Calculate SASA with a pre-built LUT and optional experimental correction.
        pub fn calculateSasaWithLutAndCorrection(
            allocator: Allocator,
            input: AtomInput,
            config: Cfg,
            lut: *const Lut,
            correction: Correction,
        ) !Result {
            const n_atoms = input.atomCount();
            if (n_atoms == 0) return error.NoAtoms;
            std.debug.assert(config.n_points == lut.n_points);
            var buffer = try AtomsBuffer.fromInput(allocator, input);
            defer buffer.deinit();
            return calculateSasaCoreWithCorrection(allocator, buffer.atoms(), config, lut, correction);
        }

        pub fn calculateSasaAdaptiveWithLuts(
            allocator: Allocator,
            input: AtomInput,
            config: Cfg,
            adaptive: AdaptiveConfig,
            coarse_lut: *const Lut,
            fine_lut: *const Lut,
        ) !Result {
            const n_atoms = input.atomCount();
            if (n_atoms == 0) return error.NoAtoms;
            try adaptive.validate();
            std.debug.assert(adaptive.coarse_points == coarse_lut.n_points);
            std.debug.assert(adaptive.fine_points == fine_lut.n_points);
            var buffer = try AtomsBuffer.fromInput(allocator, input);
            defer buffer.deinit();
            return calculateSasaAdaptiveCore(allocator, buffer.atoms(), config, adaptive, coarse_lut, fine_lut);
        }

        /// `calculateSasaWithCorrection` for atoms already in the kernels' layout.
        pub fn calculateSasaAtomsWithCorrection(
            allocator: Allocator,
            atoms: Atoms,
            config: Cfg,
            correction: Correction,
        ) !Result {
            try validateAtoms(atoms, config);
            if (!bitmask_lut.isSupportedNPoints(config.n_points)) return error.UnsupportedNPoints;

            var lut = try Lut.init(allocator, config.n_points);
            defer lut.deinit();
            return calculateSasaCoreWithCorrection(allocator, atoms, config, &lut, correction);
        }

        /// `calculateSasaWithLutAndCorrection` for atoms already in the kernels' layout.
        pub fn calculateSasaAtomsWithLutAndCorrection(
            allocator: Allocator,
            atoms: Atoms,
            config: Cfg,
            lut: *const Lut,
            correction: Correction,
        ) !Result {
            try validateAtoms(atoms, config);
            std.debug.assert(config.n_points == lut.n_points);
            return calculateSasaCoreWithCorrection(allocator, atoms, config, lut, correction);
        }

        /// `calculateSasaParallelWithCorrection` for atoms already in the kernels' layout.
        pub fn calculateSasaParallelAtomsWithCorrection(
            allocator: Allocator,
            atoms: Atoms,
            config: Cfg,
            n_threads: usize,
            correction: Correction,
        ) !Result {
            try validateAtoms(atoms, config);
            if (!bitmask_lut.isSupportedNPoints(config.n_points)) return error.UnsupportedNPoints;

            var lut = try Lut.init(allocator, config.n_points);
            defer lut.deinit();
            return calculateSasaParallelCoreWithCorrection(allocator, atoms, config, n_threads, &lut, correction);
        }

        fn validateAtoms(atoms: Atoms, config: Cfg) !void {
            if (atoms.atomCount() == 0) return error.NoAtoms;
            try types.validateProbeRadius(T, config.probe_radius);
            try atoms.validateFiniteAndRange();
        }

        fn calculateSasaCore(
            allocator: Allocator,
            atoms: Atoms,
            config: Cfg,
            lut: *const Lut,
        ) !Result {
            return calculateSasaCoreWithCorrection(allocator, atoms, config, lut, .{});
        }

        fn calculateSasaCoreWithCorrection(
            allocator: Allocator,
            atoms: Atoms,
            config: Cfg,
            lut: *const Lut,
            correction: Correction,
        ) !Result {
            if (lut.sandwich) |*sandwich| {
                return shrake_rupley_sandwich.ShrakeRupleySandwichGen(T).calculateSasaAtomsWithLut(allocator, atoms, config, 1, sandwich, null);
            }
            const n_atoms = atoms.atomCount();

            const positions = atoms.positions;
            const radii = atoms.radii;

            var neighbor_list_data = try NList.init(allocator, positions, radii, config.probe_radius);
            defer neighbor_list_data.deinit();

            const radii_with_probe_sq = try allocator.alloc(T, n_atoms);
            defer allocator.free(radii_with_probe_sq);

            for (0..n_atoms) |i| {
                const r_probe = radii[i] + config.probe_radius;
                radii_with_probe_sq[i] = r_probe * r_probe;
            }

            const atom_areas = try allocator.alloc(T, n_atoms);
            errdefer allocator.free(atom_areas);

            var total_area: f64 = 0.0;
            for (0..n_atoms) |i| {
                const atom_radius_probe = radii[i] + config.probe_radius;
                const neighbors = neighbor_list_data.getNeighbors(i);
                const area = Self.atomSasaBitmaskWithCorrection(
                    i,
                    positions,
                    radii_with_probe_sq,
                    atom_radius_probe,
                    neighbors,
                    lut,
                    correction,
                );
                atom_areas[i] = area;
                total_area += area;
            }

            return Result{
                .total_area = total_area,
                .atom_areas = atom_areas,
                .allocator = allocator,
            };
        }

        fn calculateSasaAdaptiveCore(
            allocator: Allocator,
            atoms: Atoms,
            config: Cfg,
            adaptive: AdaptiveConfig,
            coarse_lut: *const Lut,
            fine_lut: *const Lut,
        ) !Result {
            const n_atoms = atoms.atomCount();

            const positions = atoms.positions;
            const radii = atoms.radii;

            var neighbor_list_data = try NList.init(allocator, positions, radii, config.probe_radius);
            defer neighbor_list_data.deinit();

            const radii_with_probe_sq = try allocator.alloc(T, n_atoms);
            defer allocator.free(radii_with_probe_sq);
            for (0..n_atoms) |i| {
                const r_probe = radii[i] + config.probe_radius;
                radii_with_probe_sq[i] = r_probe * r_probe;
            }

            const atom_areas = try allocator.alloc(T, n_atoms);
            errdefer allocator.free(atom_areas);

            var total_area: f64 = 0.0;
            for (0..n_atoms) |i| {
                const atom_radius_probe = radii[i] + config.probe_radius;
                const neighbors = neighbor_list_data.getNeighbors(i);
                const coarse = Self.atomSasaBitmaskWithFraction(
                    i,
                    positions,
                    radii_with_probe_sq,
                    atom_radius_probe,
                    neighbors,
                    coarse_lut,
                );
                const area = if (coarse.exposed_fraction <= adaptive.low or coarse.exposed_fraction >= adaptive.high)
                    coarse.area
                else
                    Self.atomSasaBitmask(
                        i,
                        positions,
                        radii_with_probe_sq,
                        atom_radius_probe,
                        neighbors,
                        fine_lut,
                    );
                atom_areas[i] = area;
                total_area += area;
            }

            return Result{
                .total_area = total_area,
                .atom_areas = atom_areas,
                .allocator = allocator,
            };
        }

        /// Calculate SASA (parallel, generic precision).
        pub fn calculateSasaParallel(
            allocator: Allocator,
            input: AtomInput,
            config: Cfg,
            n_threads: usize,
        ) !Result {
            const n_atoms = input.atomCount();
            if (n_atoms == 0) return error.NoAtoms;
            if (!bitmask_lut.isSupportedNPoints(config.n_points)) return error.UnsupportedNPoints;

            var lut = try Lut.init(allocator, config.n_points);
            defer lut.deinit();
            var buffer = try AtomsBuffer.fromInput(allocator, input);
            defer buffer.deinit();
            return calculateSasaParallelCore(allocator, buffer.atoms(), config, n_threads, &lut);
        }

        /// Calculate SASA in parallel with optional experimental bitmask bias correction.
        pub fn calculateSasaParallelWithCorrection(
            allocator: Allocator,
            input: AtomInput,
            config: Cfg,
            n_threads: usize,
            correction: Correction,
        ) !Result {
            const n_atoms = input.atomCount();
            if (n_atoms == 0) return error.NoAtoms;
            if (!bitmask_lut.isSupportedNPoints(config.n_points)) return error.UnsupportedNPoints;

            var lut = try Lut.init(allocator, config.n_points);
            defer lut.deinit();
            var buffer = try AtomsBuffer.fromInput(allocator, input);
            defer buffer.deinit();
            return calculateSasaParallelCoreWithCorrection(allocator, buffer.atoms(), config, n_threads, &lut, correction);
        }

        /// Calculate SASA with a pre-built LUT (parallel, generic precision).
        /// Caller must ensure lut was built with config.n_points.
        pub fn calculateSasaParallelWithLut(
            allocator: Allocator,
            input: AtomInput,
            config: Cfg,
            n_threads: usize,
            lut: *const Lut,
        ) !Result {
            const n_atoms = input.atomCount();
            if (n_atoms == 0) return error.NoAtoms;
            std.debug.assert(config.n_points == lut.n_points);
            var buffer = try AtomsBuffer.fromInput(allocator, input);
            defer buffer.deinit();
            return calculateSasaParallelCore(allocator, buffer.atoms(), config, n_threads, lut);
        }

        /// Calculate SASA in parallel with a pre-built LUT and optional correction.
        pub fn calculateSasaParallelWithLutAndCorrection(
            allocator: Allocator,
            input: AtomInput,
            config: Cfg,
            n_threads: usize,
            lut: *const Lut,
            correction: Correction,
        ) !Result {
            const n_atoms = input.atomCount();
            if (n_atoms == 0) return error.NoAtoms;
            std.debug.assert(config.n_points == lut.n_points);
            var buffer = try AtomsBuffer.fromInput(allocator, input);
            defer buffer.deinit();
            return calculateSasaParallelCoreWithCorrection(allocator, buffer.atoms(), config, n_threads, lut, correction);
        }

        pub fn calculateSasaAdaptiveParallelWithLuts(
            allocator: Allocator,
            input: AtomInput,
            config: Cfg,
            adaptive: AdaptiveConfig,
            n_threads: usize,
            coarse_lut: *const Lut,
            fine_lut: *const Lut,
        ) !Result {
            const n_atoms = input.atomCount();
            if (n_atoms == 0) return error.NoAtoms;
            try adaptive.validate();
            std.debug.assert(adaptive.coarse_points == coarse_lut.n_points);
            std.debug.assert(adaptive.fine_points == fine_lut.n_points);
            var buffer = try AtomsBuffer.fromInput(allocator, input);
            defer buffer.deinit();
            return calculateSasaAdaptiveParallelCore(allocator, buffer.atoms(), config, adaptive, n_threads, coarse_lut, fine_lut);
        }

        fn calculateSasaParallelCore(
            allocator: Allocator,
            atoms: Atoms,
            config: Cfg,
            n_threads: usize,
            lut: *const Lut,
        ) !Result {
            return calculateSasaParallelCoreWithCorrection(allocator, atoms, config, n_threads, lut, .{});
        }

        fn calculateSasaParallelCoreWithCorrection(
            allocator: Allocator,
            atoms: Atoms,
            config: Cfg,
            n_threads: usize,
            lut: *const Lut,
            correction: Correction,
        ) !Result {
            if (lut.sandwich) |*sandwich| {
                return shrake_rupley_sandwich.ShrakeRupleySandwichGen(T).calculateSasaAtomsWithLut(allocator, atoms, config, n_threads, sandwich, null);
            }
            const n_atoms = atoms.atomCount();
            const actual_threads = if (n_threads == 0)
                try std.Thread.getCpuCount()
            else
                n_threads;

            const positions = atoms.positions;
            const radii = atoms.radii;

            var neighbor_list_data = try NList.initParallel(allocator, positions, radii, config.probe_radius, actual_threads);
            defer neighbor_list_data.deinit();

            const radii_with_probe_sq = try allocator.alloc(T, n_atoms);
            defer allocator.free(radii_with_probe_sq);

            for (0..n_atoms) |i| {
                const r_probe = radii[i] + config.probe_radius;
                radii_with_probe_sq[i] = r_probe * r_probe;
            }

            const atom_areas = try allocator.alloc(T, n_atoms);
            errdefer allocator.free(atom_areas);

            const ctx = Self.ParallelContext{
                .positions = positions,
                .radii = radii,
                .radii_with_probe_sq = radii_with_probe_sq,
                .neighbor_list_data = &neighbor_list_data,
                .probe_radius = config.probe_radius,
                .atom_areas = atom_areas,
                .lut = lut,
                .correction = correction,
            };

            const chunk_size = @max(64, n_atoms / (actual_threads * 4));

            const total_area = try thread_pool.parallelFor(
                Self.ParallelContext,
                f64,
                allocator,
                actual_threads,
                Self.parallelSasaWorker,
                ctx,
                n_atoms,
                chunk_size,
                Self.sumReducer,
            );

            return Result{
                .total_area = total_area,
                .atom_areas = atom_areas,
                .allocator = allocator,
            };
        }

        fn calculateSasaAdaptiveParallelCore(
            allocator: Allocator,
            atoms: Atoms,
            config: Cfg,
            adaptive: AdaptiveConfig,
            n_threads: usize,
            coarse_lut: *const Lut,
            fine_lut: *const Lut,
        ) !Result {
            const n_atoms = atoms.atomCount();
            const actual_threads = if (n_threads == 0)
                try std.Thread.getCpuCount()
            else
                n_threads;

            const positions = atoms.positions;
            const radii = atoms.radii;

            var neighbor_list_data = try NList.initParallel(allocator, positions, radii, config.probe_radius, actual_threads);
            defer neighbor_list_data.deinit();

            const radii_with_probe_sq = try allocator.alloc(T, n_atoms);
            defer allocator.free(radii_with_probe_sq);
            for (0..n_atoms) |i| {
                const r_probe = radii[i] + config.probe_radius;
                radii_with_probe_sq[i] = r_probe * r_probe;
            }

            const atom_areas = try allocator.alloc(T, n_atoms);
            errdefer allocator.free(atom_areas);

            const ctx = Self.AdaptiveParallelContext{
                .positions = positions,
                .radii = radii,
                .radii_with_probe_sq = radii_with_probe_sq,
                .neighbor_list_data = &neighbor_list_data,
                .probe_radius = config.probe_radius,
                .atom_areas = atom_areas,
                .adaptive = adaptive,
                .coarse_lut = coarse_lut,
                .fine_lut = fine_lut,
            };

            const chunk_size = @max(64, n_atoms / (actual_threads * 4));

            const total_area = try thread_pool.parallelFor(
                Self.AdaptiveParallelContext,
                f64,
                allocator,
                actual_threads,
                Self.parallelAdaptiveSasaWorker,
                ctx,
                n_atoms,
                chunk_size,
                Self.sumReducer,
            );

            return Result{
                .total_area = total_area,
                .atom_areas = atom_areas,
                .allocator = allocator,
            };
        }
    };
}

/// f32 precision bitmask Shrake-Rupley implementation.
pub const ShrakeRupleyBitmaskf32 = ShrakeRupleyBitmaskGen(f32);

/// Convenience function: Calculate bitmask SASA using f32 precision (single-threaded).
pub fn calculateSasaf32(allocator: Allocator, input: AtomInput, config: ConfigGen(f32)) !SasaResultGen(f32) {
    return ShrakeRupleyBitmaskf32.calculateSasa(allocator, input, config);
}

/// Convenience function: Calculate bitmask SASA using f32 precision (parallel).
pub fn calculateSasaParallelf32(allocator: Allocator, input: AtomInput, config: ConfigGen(f32), n_threads: usize) !SasaResultGen(f32) {
    return ShrakeRupleyBitmaskf32.calculateSasaParallel(allocator, input, config, n_threads);
}

// =============================================================================
// Tests
// =============================================================================

test "bitmask correction leaves boundary fractions unchanged" {
    try std.testing.expectEqual(@as(f64, 0.0), applyBitmaskCorrection(f64, 0.0, 0.5));
    try std.testing.expectEqual(@as(f64, 1.0), applyBitmaskCorrection(f64, 1.0, 0.5));
}

test "bitmask correction increases partially exposed fraction" {
    const corrected = applyBitmaskCorrection(f64, 0.5, 0.2);
    try std.testing.expectApproxEqAbs(@as(f64, 0.55), corrected, 1e-12);
}

test "bitmask correction increases partially occluded atom area" {
    const allocator = std.testing.allocator;

    const x = try allocator.dupe(f64, &.{ 0.0, 2.5 });
    const y = try allocator.dupe(f64, &.{ 0.0, 0.0 });
    const z = try allocator.dupe(f64, &.{ 0.0, 0.0 });
    const r = try allocator.dupe(f64, &.{ 1.5, 1.5 });

    var input = AtomInput{
        .x = x,
        .y = y,
        .z = z,
        .r = r,
        .allocator = allocator,
    };
    defer input.deinit();

    const config = Config{ .n_points = 128, .probe_radius = 1.4 };
    var raw = try ShrakeRupleyBitmaskGen(f64).calculateSasaWithCorrection(allocator, input, config, .{});
    defer raw.deinit();
    var corrected = try ShrakeRupleyBitmaskGen(f64).calculateSasaWithCorrection(
        allocator,
        input,
        config,
        .{ .enabled = true, .coeff = 0.2 },
    );
    defer corrected.deinit();

    try std.testing.expect(corrected.total_area > raw.total_area);
}

test "bitmask correction works with prebuilt LUT" {
    const allocator = std.testing.allocator;

    const x = try allocator.dupe(f64, &.{ 0.0, 2.5 });
    const y = try allocator.dupe(f64, &.{ 0.0, 0.0 });
    const z = try allocator.dupe(f64, &.{ 0.0, 0.0 });
    const r = try allocator.dupe(f64, &.{ 1.5, 1.5 });

    var input = AtomInput{
        .x = x,
        .y = y,
        .z = z,
        .r = r,
        .allocator = allocator,
    };
    defer input.deinit();

    const config = Config{ .n_points = 128, .probe_radius = 1.4 };
    var lut = try bitmask_lut.BitmaskLut.init(allocator, config.n_points);
    defer lut.deinit();

    var raw = try ShrakeRupleyBitmaskGen(f64).calculateSasaWithLutAndCorrection(allocator, input, config, &lut, .{});
    defer raw.deinit();
    var corrected = try ShrakeRupleyBitmaskGen(f64).calculateSasaWithLutAndCorrection(
        allocator,
        input,
        config,
        &lut,
        .{ .enabled = true, .coeff = 0.2 },
    );
    defer corrected.deinit();

    try std.testing.expect(corrected.total_area > raw.total_area);
}

test "bitmask calculateSasa - single isolated atom" {
    const allocator = std.testing.allocator;

    const x = try allocator.alloc(f64, 1);
    const y = try allocator.alloc(f64, 1);
    const z = try allocator.alloc(f64, 1);
    const r = try allocator.alloc(f64, 1);
    x[0] = 0.0;
    y[0] = 0.0;
    z[0] = 0.0;
    r[0] = 1.0;

    var input = AtomInput{
        .x = x,
        .y = y,
        .z = z,
        .r = r,
        .allocator = allocator,
    };
    defer input.deinit();

    const config = Config{
        .n_points = 128,
        .probe_radius = 1.4,
    };

    var result = try calculateSasa(allocator, input, config);
    defer result.deinit();

    // Expected: 4π * (r + probe)²
    const expected_radius = r[0] + config.probe_radius;
    const expected_area = 4.0 * std.math.pi * expected_radius * expected_radius;

    try std.testing.expectEqual(@as(usize, 1), result.atom_areas.len);
    try std.testing.expectApproxEqRel(expected_area, result.total_area, 0.01);
    try std.testing.expectApproxEqRel(expected_area, result.atom_areas[0], 0.01);
}

test "bitmask calculateSasa - two far apart atoms" {
    const allocator = std.testing.allocator;

    const x = try allocator.alloc(f64, 2);
    const y = try allocator.alloc(f64, 2);
    const z = try allocator.alloc(f64, 2);
    const r = try allocator.alloc(f64, 2);
    x[0] = 0.0;
    y[0] = 0.0;
    z[0] = 0.0;
    r[0] = 1.0;
    x[1] = 100.0;
    y[1] = 0.0;
    z[1] = 0.0;
    r[1] = 1.0;

    var input = AtomInput{
        .x = x,
        .y = y,
        .z = z,
        .r = r,
        .allocator = allocator,
    };
    defer input.deinit();

    const config = Config{
        .n_points = 128,
        .probe_radius = 1.4,
    };

    var result = try calculateSasa(allocator, input, config);
    defer result.deinit();

    const expected_radius = r[0] + config.probe_radius;
    const expected_area = 4.0 * std.math.pi * expected_radius * expected_radius;
    const expected_total = expected_area * 2.0;

    try std.testing.expectEqual(@as(usize, 2), result.atom_areas.len);
    try std.testing.expectApproxEqRel(expected_total, result.total_area, 0.01);
    try std.testing.expectApproxEqRel(expected_area, result.atom_areas[0], 0.01);
    try std.testing.expectApproxEqRel(expected_area, result.atom_areas[1], 0.01);
}

test "bitmask calculateSasa - two overlapping atoms" {
    const allocator = std.testing.allocator;

    const x = try allocator.alloc(f64, 2);
    const y = try allocator.alloc(f64, 2);
    const z = try allocator.alloc(f64, 2);
    const r = try allocator.alloc(f64, 2);
    x[0] = 0.0;
    y[0] = 0.0;
    z[0] = 0.0;
    r[0] = 1.0;
    x[1] = 2.0;
    y[1] = 0.0;
    z[1] = 0.0;
    r[1] = 1.0;

    var input = AtomInput{
        .x = x,
        .y = y,
        .z = z,
        .r = r,
        .allocator = allocator,
    };
    defer input.deinit();

    const config = Config{
        .n_points = 128,
        .probe_radius = 1.4,
    };

    var result = try calculateSasa(allocator, input, config);
    defer result.deinit();

    // Total should be less than 2 * full_area due to burial
    const expected_radius = r[0] + config.probe_radius;
    const full_area = 4.0 * std.math.pi * expected_radius * expected_radius;
    const full_total = full_area * 2.0;

    try std.testing.expectEqual(@as(usize, 2), result.atom_areas.len);
    try std.testing.expect(result.total_area < full_total);
    try std.testing.expect(result.total_area > 0.0);
    try std.testing.expect(result.atom_areas[0] < full_area);
    try std.testing.expect(result.atom_areas[1] < full_area);
}

test "bitmask calculateSasa - unsupported n_points" {
    const allocator = std.testing.allocator;

    const x = try allocator.alloc(f64, 1);
    const y = try allocator.alloc(f64, 1);
    const z = try allocator.alloc(f64, 1);
    const r = try allocator.alloc(f64, 1);
    x[0] = 0.0;
    y[0] = 0.0;
    z[0] = 0.0;
    r[0] = 1.0;

    var input = AtomInput{
        .x = x,
        .y = y,
        .z = z,
        .r = r,
        .allocator = allocator,
    };
    defer input.deinit();

    const config = Config{
        .n_points = 2048,
        .probe_radius = 1.4,
    };

    const result = calculateSasa(allocator, input, config);
    try std.testing.expectError(error.UnsupportedNPoints, result);
}

test "bitmask calculateSasa - arbitrary n_points 100" {
    const allocator = std.testing.allocator;

    const x = try allocator.alloc(f64, 1);
    const y = try allocator.alloc(f64, 1);
    const z = try allocator.alloc(f64, 1);
    const r = try allocator.alloc(f64, 1);
    x[0] = 0.0;
    y[0] = 0.0;
    z[0] = 0.0;
    r[0] = 1.0;

    var input = AtomInput{
        .x = x,
        .y = y,
        .z = z,
        .r = r,
        .allocator = allocator,
    };
    defer input.deinit();

    const config = Config{
        .n_points = 100,
        .probe_radius = 1.4,
    };

    var result = try calculateSasa(allocator, input, config);
    defer result.deinit();

    const expected_radius = r[0] + config.probe_radius;
    const expected_area = 4.0 * std.math.pi * expected_radius * expected_radius;
    try std.testing.expectApproxEqRel(expected_area, result.total_area, 0.02);
}

test "bitmask vs standard SR - equivalence within tolerance" {
    const allocator = std.testing.allocator;
    const shrake_rupley = @import("shrake_rupley.zig");

    // Set up a 4-atom system
    const x = try allocator.alloc(f64, 4);
    const y = try allocator.alloc(f64, 4);
    const z = try allocator.alloc(f64, 4);
    const r = try allocator.alloc(f64, 4);

    x[0] = 0.0;
    y[0] = 0.0;
    z[0] = 0.0;
    r[0] = 1.5;
    x[1] = 2.5;
    y[1] = 0.0;
    z[1] = 0.0;
    r[1] = 1.0;
    x[2] = 0.0;
    y[2] = 2.5;
    z[2] = 0.0;
    r[2] = 1.2;
    x[3] = 1.5;
    y[3] = 1.5;
    z[3] = 1.5;
    r[3] = 1.0;

    // Need two separate inputs since deinit will free the same arrays
    const x2 = try allocator.alloc(f64, 4);
    const y2 = try allocator.alloc(f64, 4);
    const z2 = try allocator.alloc(f64, 4);
    const r2 = try allocator.alloc(f64, 4);
    @memcpy(x2, x);
    @memcpy(y2, y);
    @memcpy(z2, z);
    @memcpy(r2, r);

    var input_bitmask = AtomInput{
        .x = x,
        .y = y,
        .z = z,
        .r = r,
        .allocator = allocator,
    };
    defer input_bitmask.deinit();

    var input_standard = AtomInput{
        .x = x2,
        .y = y2,
        .z = z2,
        .r = r2,
        .allocator = allocator,
    };
    defer input_standard.deinit();

    const config = Config{
        .n_points = 128,
        .probe_radius = 1.4,
    };

    var result_bitmask = try calculateSasa(allocator, input_bitmask, config);
    defer result_bitmask.deinit();

    var result_standard = try shrake_rupley.calculateSasa(allocator, input_standard, config);
    defer result_standard.deinit();

    // Total areas should be within 10% of each other (bitmask with octahedral encoding is approximate)
    try std.testing.expectApproxEqRel(result_standard.total_area, result_bitmask.total_area, 0.10);

    // Per-atom areas should be within 15% tolerance
    // Octahedral grid quantization can cause larger per-atom deviations
    for (0..4) |i| {
        if (result_standard.atom_areas[i] > 0.1) {
            try std.testing.expectApproxEqRel(
                result_standard.atom_areas[i],
                result_bitmask.atom_areas[i],
                0.15,
            );
        }
    }
}

test "bitmask calculateSasa - NoAtoms error" {
    const allocator = std.testing.allocator;

    const x = try allocator.alloc(f64, 0);
    const y = try allocator.alloc(f64, 0);
    const z = try allocator.alloc(f64, 0);
    const r = try allocator.alloc(f64, 0);

    var input = AtomInput{
        .x = x,
        .y = y,
        .z = z,
        .r = r,
        .allocator = allocator,
    };
    defer input.deinit();

    const config = Config{
        .n_points = 128,
        .probe_radius = 1.4,
    };

    const result = calculateSasa(allocator, input, config);
    try std.testing.expectError(error.NoAtoms, result);
}

test "bitmask calculateSasa - completely buried atom" {
    const allocator = std.testing.allocator;

    // Place a small atom surrounded by large overlapping neighbors
    const n = 7;
    const x = try allocator.alloc(f64, n);
    const y = try allocator.alloc(f64, n);
    const z = try allocator.alloc(f64, n);
    const r = try allocator.alloc(f64, n);

    // Central small atom
    x[0] = 0.0;
    y[0] = 0.0;
    z[0] = 0.0;
    r[0] = 0.5;

    // 6 large surrounding atoms at ±1 along each axis
    const offsets = [_][3]f64{ .{ 1.0, 0, 0 }, .{ -1.0, 0, 0 }, .{ 0, 1.0, 0 }, .{ 0, -1.0, 0 }, .{ 0, 0, 1.0 }, .{ 0, 0, -1.0 } };
    for (offsets, 0..) |off, idx| {
        x[idx + 1] = off[0];
        y[idx + 1] = off[1];
        z[idx + 1] = off[2];
        r[idx + 1] = 2.0;
    }

    var input = AtomInput{
        .x = x,
        .y = y,
        .z = z,
        .r = r,
        .allocator = allocator,
    };
    defer input.deinit();

    const config = Config{
        .n_points = 128,
        .probe_radius = 1.4,
    };

    var result = try calculateSasa(allocator, input, config);
    defer result.deinit();

    // Central atom should be nearly or completely buried
    try std.testing.expect(result.atom_areas[0] < 1.0);
}

test "bitmask calculateSasa - n_points 256" {
    const allocator = std.testing.allocator;

    const x = try allocator.alloc(f64, 2);
    const y = try allocator.alloc(f64, 2);
    const z = try allocator.alloc(f64, 2);
    const r = try allocator.alloc(f64, 2);
    x[0] = 0.0;
    y[0] = 0.0;
    z[0] = 0.0;
    r[0] = 1.0;
    x[1] = 2.0;
    y[1] = 0.0;
    z[1] = 0.0;
    r[1] = 1.0;

    var input = AtomInput{
        .x = x,
        .y = y,
        .z = z,
        .r = r,
        .allocator = allocator,
    };
    defer input.deinit();

    const config = Config{
        .n_points = 256,
        .probe_radius = 1.4,
    };

    var result = try calculateSasa(allocator, input, config);
    defer result.deinit();

    const expected_radius = r[0] + config.probe_radius;
    const full_area = 4.0 * std.math.pi * expected_radius * expected_radius;

    // Both should be partially buried
    try std.testing.expect(result.atom_areas[0] < full_area);
    try std.testing.expect(result.atom_areas[0] > 0.0);
    try std.testing.expect(result.total_area > 0.0);
    try std.testing.expect(result.total_area < full_area * 2.0);
}

test "adaptive bitmask accepts isolated atoms from coarse pass" {
    const allocator = std.testing.allocator;

    const x = try allocator.alloc(f64, 1);
    const y = try allocator.alloc(f64, 1);
    const z = try allocator.alloc(f64, 1);
    const r = try allocator.alloc(f64, 1);
    x[0] = 0.0;
    y[0] = 0.0;
    z[0] = 0.0;
    r[0] = 1.0;

    var input = AtomInput{ .x = x, .y = y, .z = z, .r = r, .allocator = allocator };
    defer input.deinit();

    var coarse_lut = try BitmaskLut.init(allocator, 64);
    defer coarse_lut.deinit();
    var fine_lut = try BitmaskLut.init(allocator, 256);
    defer fine_lut.deinit();

    const config = Config{ .n_points = 256, .probe_radius = 1.4 };
    const adaptive = ShrakeRupleyBitmaskGen(f64).AdaptiveConfig{
        .coarse_points = 64,
        .fine_points = 256,
        .low = 0.05,
        .high = 0.95,
    };

    var adaptive_result = try ShrakeRupleyBitmaskGen(f64).calculateSasaAdaptiveWithLuts(
        allocator,
        input,
        config,
        adaptive,
        &coarse_lut,
        &fine_lut,
    );
    defer adaptive_result.deinit();

    var coarse_result = try ShrakeRupleyBitmaskGen(f64).calculateSasaWithLut(allocator, input, .{ .n_points = 64, .probe_radius = 1.4 }, &coarse_lut);
    defer coarse_result.deinit();

    try std.testing.expectApproxEqAbs(coarse_result.total_area, adaptive_result.total_area, 1e-9);
    try std.testing.expectApproxEqAbs(coarse_result.atom_areas[0], adaptive_result.atom_areas[0], 1e-9);
}

test "adaptive bitmask recomputes boundary atoms with fine pass" {
    const allocator = std.testing.allocator;

    const x = try allocator.alloc(f64, 2);
    const y = try allocator.alloc(f64, 2);
    const z = try allocator.alloc(f64, 2);
    const r = try allocator.alloc(f64, 2);
    x[0] = 0.0;
    y[0] = 0.0;
    z[0] = 0.0;
    r[0] = 1.0;
    x[1] = 2.0;
    y[1] = 0.0;
    z[1] = 0.0;
    r[1] = 1.0;

    var input = AtomInput{ .x = x, .y = y, .z = z, .r = r, .allocator = allocator };
    defer input.deinit();

    var coarse_lut = try BitmaskLut.init(allocator, 64);
    defer coarse_lut.deinit();
    var fine_lut = try BitmaskLut.init(allocator, 256);
    defer fine_lut.deinit();

    const config = Config{ .n_points = 256, .probe_radius = 1.4 };
    const adaptive = ShrakeRupleyBitmaskGen(f64).AdaptiveConfig{
        .coarse_points = 64,
        .fine_points = 256,
        .low = 0.05,
        .high = 0.95,
    };

    var adaptive_result = try ShrakeRupleyBitmaskGen(f64).calculateSasaAdaptiveWithLuts(
        allocator,
        input,
        config,
        adaptive,
        &coarse_lut,
        &fine_lut,
    );
    defer adaptive_result.deinit();

    var fine_result = try ShrakeRupleyBitmaskGen(f64).calculateSasaWithLut(allocator, input, config, &fine_lut);
    defer fine_result.deinit();

    try std.testing.expectApproxEqAbs(fine_result.total_area, adaptive_result.total_area, 1e-9);
    for (0..fine_result.atom_areas.len) |i| {
        try std.testing.expectApproxEqAbs(fine_result.atom_areas[i], adaptive_result.atom_areas[i], 1e-9);
    }
}

test "bitmask calculateSasaf32 - single atom" {
    const allocator = std.testing.allocator;

    const x = try allocator.alloc(f64, 1);
    const y = try allocator.alloc(f64, 1);
    const z = try allocator.alloc(f64, 1);
    const r = try allocator.alloc(f64, 1);
    x[0] = 0.0;
    y[0] = 0.0;
    z[0] = 0.0;
    r[0] = 1.0;

    var input = AtomInput{
        .x = x,
        .y = y,
        .z = z,
        .r = r,
        .allocator = allocator,
    };
    defer input.deinit();

    const config = types.Configf32{
        .n_points = 128,
        .probe_radius = 1.4,
    };

    var result = try calculateSasaf32(allocator, input, config);
    defer result.deinit();

    const expected_radius: f32 = 1.0 + 1.4;
    const expected_area = 4.0 * std.math.pi * expected_radius * expected_radius;

    try std.testing.expectEqual(@as(usize, 1), result.atom_areas.len);
    try std.testing.expectApproxEqRel(expected_area, result.total_area, 0.02);
}

// =============================================================================
// Thread spawn failure (thread quota reached while the pool is starting)
// =============================================================================

/// Number of atoms in `fillSpawnFailureGrid`: enough for calculateSasaParallel
/// to split the work into several chunks (the minimum chunk size is 64).
const spawn_failure_n_atoms = 400;

/// Fill a grid of overlapping atoms.
fn fillSpawnFailureGrid(x: []f64, y: []f64, z: []f64, r: []f64) void {
    for (x, y, z, r, 0..) |*xi, *yi, *zi, *ri, i| {
        xi.* = @as(f64, @floatFromInt(i % 8)) * 3.0;
        yi.* = @as(f64, @floatFromInt((i / 8) % 8)) * 3.0;
        zi.* = @as(f64, @floatFromInt(i / 64)) * 3.0;
        ri.* = 1.2 + @as(f64, @floatFromInt(i % 5)) * 0.1;
    }
}

test "bitmask calculateSasaParallel - spawn failure after K workers matches sequential" {
    const allocator = std.testing.allocator;

    var x: [spawn_failure_n_atoms]f64 = undefined;
    var y: [spawn_failure_n_atoms]f64 = undefined;
    var z: [spawn_failure_n_atoms]f64 = undefined;
    var r: [spawn_failure_n_atoms]f64 = undefined;
    fillSpawnFailureGrid(&x, &y, &z, &r);
    const input = AtomInput{ .x = &x, .y = &y, .z = &z, .r = &r, .allocator = allocator };

    const config = Config{ .n_points = 128, .probe_radius = 1.4 };
    const config_f32 = ConfigGen(f32){ .n_points = 128, .probe_radius = 1.4 };

    var sequential = try calculateSasa(allocator, input, config);
    defer sequential.deinit();
    var sequential_f32 = try calculateSasaf32(allocator, input, config_f32);
    defer sequential_f32.deinit();

    // K == n_threads is the run without a failure.
    const n_threads = 4;
    for (0..n_threads + 1) |k| {
        {
            thread_pool.testing.spawns_until_failure = k;
            defer thread_pool.testing.spawns_until_failure = null;

            var parallel = try calculateSasaParallel(allocator, input, config, n_threads);
            defer parallel.deinit();

            // No worker may outlive the call: its buffers are already freed.
            try std.testing.expectEqual(@as(usize, 0), thread_pool.testing.live_workers.load(.monotonic));
            try std.testing.expectEqualSlices(f64, sequential.atom_areas, parallel.atom_areas);
            try std.testing.expectApproxEqRel(sequential.total_area, parallel.total_area, 1e-12);
        }
        {
            thread_pool.testing.spawns_until_failure = k;
            defer thread_pool.testing.spawns_until_failure = null;

            var parallel = try calculateSasaParallelf32(allocator, input, config_f32, n_threads);
            defer parallel.deinit();

            try std.testing.expectEqual(@as(usize, 0), thread_pool.testing.live_workers.load(.monotonic));
            try std.testing.expectEqualSlices(f32, sequential_f32.atom_areas, parallel.atom_areas);
            try std.testing.expectApproxEqRel(sequential_f32.total_area, parallel.total_area, 1e-5);
        }
    }
}

test "adaptive bitmask parallel - spawn failure after K workers matches sequential" {
    const allocator = std.testing.allocator;
    const Bitmask = ShrakeRupleyBitmaskGen(f64);

    var x: [spawn_failure_n_atoms]f64 = undefined;
    var y: [spawn_failure_n_atoms]f64 = undefined;
    var z: [spawn_failure_n_atoms]f64 = undefined;
    var r: [spawn_failure_n_atoms]f64 = undefined;
    fillSpawnFailureGrid(&x, &y, &z, &r);
    const input = AtomInput{ .x = &x, .y = &y, .z = &z, .r = &r, .allocator = allocator };

    var coarse_lut = try BitmaskLut.init(allocator, 64);
    defer coarse_lut.deinit();
    var fine_lut = try BitmaskLut.init(allocator, 256);
    defer fine_lut.deinit();

    const config = Config{ .n_points = 256, .probe_radius = 1.4 };
    const adaptive = Bitmask.AdaptiveConfig{
        .coarse_points = 64,
        .fine_points = 256,
        .low = 0.05,
        .high = 0.95,
    };

    var sequential = try Bitmask.calculateSasaAdaptiveWithLuts(allocator, input, config, adaptive, &coarse_lut, &fine_lut);
    defer sequential.deinit();

    const n_threads = 4;
    for (0..n_threads + 1) |k| {
        thread_pool.testing.spawns_until_failure = k;
        defer thread_pool.testing.spawns_until_failure = null;

        var parallel = try Bitmask.calculateSasaAdaptiveParallelWithLuts(
            allocator,
            input,
            config,
            adaptive,
            n_threads,
            &coarse_lut,
            &fine_lut,
        );
        defer parallel.deinit();

        try std.testing.expectEqual(@as(usize, 0), thread_pool.testing.live_workers.load(.monotonic));
        try std.testing.expectEqualSlices(f64, sequential.atom_areas, parallel.atom_areas);
        try std.testing.expectApproxEqRel(sequential.total_area, parallel.total_area, 1e-12);
    }
}

// Far-apart atoms (issue #428): the neighbor grid used to be sized by the bounding box.

test "bitmask calculateSasa - far-apart atoms are isolated spheres" {
    const allocator = std.testing.allocator;

    // A second atom far from one at the origin. The dense grid of the first case had more
    // cells than a usize can count; the second needed hundreds of MB.
    const cases = [_]struct { position: [3]f64, radius: f64 }{
        .{ .position = .{ 34359738352.0, 34359738352.0, 0.0 }, .radius = 2.6 },
        .{ .position = .{ 2000.0, 2000.0, 2000.0 }, .radius = 1.7 },
    };
    const config = Config{ .n_points = 64, .probe_radius = 1.4 };
    const config_f32 = ConfigGen(f32){ .n_points = 64, .probe_radius = 1.4 };

    for (cases) |case| {
        var x = [_]f64{ 0.0, case.position[0] };
        var y = [_]f64{ 0.0, case.position[1] };
        var z = [_]f64{ 0.0, case.position[2] };
        var r = [_]f64{ case.radius, case.radius };
        const input = AtomInput{
            .x = &x,
            .y = &y,
            .z = &z,
            .r = &r,
            .allocator = allocator,
        };
        const expected = 4.0 * std.math.pi * (case.radius + 1.4) * (case.radius + 1.4);
        const expected_f32: f32 = @floatCast(expected);

        var sequential = try calculateSasa(allocator, input, config);
        defer sequential.deinit();
        var parallel = try calculateSasaParallel(allocator, input, config, 4);
        defer parallel.deinit();
        var sequential_f32 = try calculateSasaf32(allocator, input, config_f32);
        defer sequential_f32.deinit();
        var parallel_f32 = try calculateSasaParallelf32(allocator, input, config_f32, 4);
        defer parallel_f32.deinit();

        for (0..2) |i| {
            try std.testing.expectApproxEqRel(expected, sequential.atom_areas[i], 1e-12);
            try std.testing.expectApproxEqRel(expected, parallel.atom_areas[i], 1e-12);
            try std.testing.expectApproxEqRel(expected_f32, sequential_f32.atom_areas[i], 1e-6);
            try std.testing.expectApproxEqRel(expected_f32, parallel_f32.atom_areas[i], 1e-6);
        }
    }
}

test "bitmask calculateSasa - extreme finite coordinates" {
    const allocator = std.testing.allocator;

    const config = Config{ .n_points = 64, .probe_radius = 1.4 };
    const config_f32 = ConfigGen(f32){ .n_points = 64, .probe_radius = 1.4 };
    const expected = 4.0 * std.math.pi * 3.1 * 3.1;

    var x = [_]f64{ 0.0, 1.0e30 };
    var y = [_]f64{ 0.0, -1.0e30 };
    var z = [_]f64{ 0.0, 1.0e30 };
    var r = [_]f64{ 1.7, 1.7 };
    const input = AtomInput{
        .x = &x,
        .y = &y,
        .z = &z,
        .r = &r,
        .allocator = allocator,
    };

    // 1e30 is representable in both precisions: two isolated spheres
    {
        var result = try calculateSasa(allocator, input, config);
        defer result.deinit();
        var result_f32 = try calculateSasaf32(allocator, input, config_f32);
        defer result_f32.deinit();
        for (0..2) |i| {
            try std.testing.expectApproxEqRel(expected, result.atom_areas[i], 1e-12);
            try std.testing.expectApproxEqRel(@as(f32, @floatCast(expected)), result_f32.atom_areas[i], 1e-6);
        }
    }

    // 1e300 is representable in f64 only: f32 reports an error instead of building a grid
    // from infinite coordinates
    x[1] = 1.0e300;
    y[1] = -1.0e300;
    z[1] = 1.0e300;
    {
        var result = try calculateSasa(allocator, input, config);
        defer result.deinit();
        for (0..2) |i| {
            try std.testing.expectApproxEqRel(expected, result.atom_areas[i], 1e-12);
        }
        try std.testing.expectError(error.CoordinateRangeTooLarge, calculateSasaf32(allocator, input, config_f32));
        try std.testing.expectError(error.CoordinateRangeTooLarge, calculateSasaParallelf32(allocator, input, config_f32, 4));
    }
}

test "bitmask calculateSasa - a stray distant atom does not change the other areas" {
    const allocator = std.testing.allocator;

    // A 3 x 3 x 3 block of overlapping atoms, then one atom at a sentinel coordinate
    const n_compact = 27;
    var x: [n_compact + 1]f64 = undefined;
    var y: [n_compact + 1]f64 = undefined;
    var z: [n_compact + 1]f64 = undefined;
    var r: [n_compact + 1]f64 = undefined;
    for (0..n_compact) |i| {
        x[i] = @as(f64, @floatFromInt(i % 3)) * 2.9;
        y[i] = @as(f64, @floatFromInt((i / 3) % 3)) * 3.1;
        z[i] = @as(f64, @floatFromInt(i / 9)) * 2.7;
        r[i] = 1.2 + @as(f64, @floatFromInt(i % 5)) * 0.15;
    }
    x[n_compact] = 9999.999;
    y[n_compact] = 9999.999;
    z[n_compact] = 9999.999;
    r[n_compact] = 1.7;

    const compact_input = AtomInput{
        .x = x[0..n_compact],
        .y = y[0..n_compact],
        .z = z[0..n_compact],
        .r = r[0..n_compact],
        .allocator = allocator,
    };
    const stray_input = AtomInput{
        .x = &x,
        .y = &y,
        .z = &z,
        .r = &r,
        .allocator = allocator,
    };
    const config = Config{ .n_points = 64, .probe_radius = 1.4 };
    const config_f32 = ConfigGen(f32){ .n_points = 64, .probe_radius = 1.4 };
    const isolated = 4.0 * std.math.pi * 3.1 * 3.1;

    var compact = try calculateSasa(allocator, compact_input, config);
    defer compact.deinit();
    var stray = try calculateSasa(allocator, stray_input, config);
    defer stray.deinit();
    var compact_f32 = try calculateSasaf32(allocator, compact_input, config_f32);
    defer compact_f32.deinit();
    var stray_f32 = try calculateSasaf32(allocator, stray_input, config_f32);
    defer stray_f32.deinit();

    // The atom in the middle of the block is buried, so the block is a real test
    try std.testing.expect(compact.atom_areas[13] < compact.atom_areas[0]);

    // The stray atom extends the neighbor grid without changing its cells, so every other
    // atom keeps the same neighbor list and gets exactly the same area.
    try std.testing.expectEqualSlices(f64, compact.atom_areas, stray.atom_areas[0..n_compact]);
    try std.testing.expectEqualSlices(f32, compact_f32.atom_areas, stray_f32.atom_areas[0..n_compact]);
    try std.testing.expectApproxEqRel(isolated, stray.atom_areas[n_compact], 1e-12);
    try std.testing.expectApproxEqRel(@as(f32, @floatCast(isolated)), stray_f32.atom_areas[n_compact], 1e-6);
}

// =============================================================================
// f32 totals
// =============================================================================

/// What `total_area` of an f32 result has to be: the sum of the per-atom
/// areas accumulated in f64. Also checks that the test can tell the
/// difference, i.e. that an f32 accumulator gives another value on these
/// areas, and that their f64 sum does not depend on the order of the
/// additions, which the comparison across thread counts relies on (the thread
/// pool adds per-chunk sums).
fn expectedF32Total(atom_areas: []const f32) !f64 {
    var forward: f64 = 0.0;
    var in_f32: f32 = 0.0;
    for (atom_areas) |area| {
        forward += area;
        in_f32 += area;
    }
    var backward: f64 = 0.0;
    var i = atom_areas.len;
    while (i > 0) : (i -= 1) backward += atom_areas[i - 1];

    try std.testing.expectEqual(forward, backward);
    try std.testing.expect(@as(f64, in_f32) != forward);
    return forward;
}

test "bitmask f32 total_area is the f64 sum of the per-atom areas, for any thread count" {
    const allocator = std.testing.allocator;
    const Bitmask = ShrakeRupleyBitmaskGen(f32);

    var x: [spawn_failure_n_atoms]f64 = undefined;
    var y: [spawn_failure_n_atoms]f64 = undefined;
    var z: [spawn_failure_n_atoms]f64 = undefined;
    var r: [spawn_failure_n_atoms]f64 = undefined;
    fillSpawnFailureGrid(&x, &y, &z, &r);
    const input = AtomInput{ .x = &x, .y = &y, .z = &z, .r = &r, .allocator = allocator };

    const config = ConfigGen(f32){ .n_points = 128, .probe_radius = 1.4 };

    var sequential = try Bitmask.calculateSasa(allocator, input, config);
    defer sequential.deinit();
    const expected = try expectedF32Total(sequential.atom_areas);
    try std.testing.expectEqual(expected, sequential.total_area);

    for ([_]usize{ 1, 2, 4, 7 }) |n_threads| {
        var parallel = try Bitmask.calculateSasaParallel(allocator, input, config, n_threads);
        defer parallel.deinit();
        try std.testing.expectEqualSlices(f32, sequential.atom_areas, parallel.atom_areas);
        try std.testing.expectEqual(expected, parallel.total_area);
    }
}

test "adaptive bitmask f32 total_area is the f64 sum of the per-atom areas, for any thread count" {
    const allocator = std.testing.allocator;
    const Bitmask = ShrakeRupleyBitmaskGen(f32);

    var x: [spawn_failure_n_atoms]f64 = undefined;
    var y: [spawn_failure_n_atoms]f64 = undefined;
    var z: [spawn_failure_n_atoms]f64 = undefined;
    var r: [spawn_failure_n_atoms]f64 = undefined;
    fillSpawnFailureGrid(&x, &y, &z, &r);
    const input = AtomInput{ .x = &x, .y = &y, .z = &z, .r = &r, .allocator = allocator };

    var coarse_lut = try BitmaskLutGen(f32).init(allocator, 64);
    defer coarse_lut.deinit();
    var fine_lut = try BitmaskLutGen(f32).init(allocator, 256);
    defer fine_lut.deinit();

    const config = ConfigGen(f32){ .n_points = 256, .probe_radius = 1.4 };
    const adaptive = Bitmask.AdaptiveConfig{ .coarse_points = 64, .fine_points = 256, .low = 0.05, .high = 0.95 };

    var sequential = try Bitmask.calculateSasaAdaptiveWithLuts(allocator, input, config, adaptive, &coarse_lut, &fine_lut);
    defer sequential.deinit();
    const expected = try expectedF32Total(sequential.atom_areas);
    try std.testing.expectEqual(expected, sequential.total_area);

    for ([_]usize{ 1, 2, 4, 7 }) |n_threads| {
        var parallel = try Bitmask.calculateSasaAdaptiveParallelWithLuts(
            allocator,
            input,
            config,
            adaptive,
            n_threads,
            &coarse_lut,
            &fine_lut,
        );
        defer parallel.deinit();
        try std.testing.expectEqualSlices(f32, sequential.atom_areas, parallel.atom_areas);
        try std.testing.expectEqual(expected, parallel.total_area);
    }
}

const cluster_n_atoms = 300;

test "bitmask Atoms entry points from f32 coordinates match the AtomInput ones, in f32 and f64" {
    const allocator = std.testing.allocator;
    var xf: [cluster_n_atoms]f32 = undefined;
    var yf: [cluster_n_atoms]f32 = undefined;
    var zf: [cluster_n_atoms]f32 = undefined;
    var r: [cluster_n_atoms]f64 = undefined;
    test_support.fillCluster(&xf, &yf, &zf, &r);
    var x: [cluster_n_atoms]f64 = undefined;
    var y: [cluster_n_atoms]f64 = undefined;
    var z: [cluster_n_atoms]f64 = undefined;
    for (0..cluster_n_atoms) |i| {
        x[i] = xf[i];
        y[i] = yf[i];
        z[i] = zf[i];
    }
    const input = AtomInput{ .x = &x, .y = &y, .z = &z, .r = &r, .allocator = allocator };

    inline for (.{ f32, f64 }) |T| {
        const Bitmask = ShrakeRupleyBitmaskGen(T);
        var positions: [cluster_n_atoms]Vec3Gen(T) = undefined;
        try types.gatherPositions(T, &positions, &xf, &yf, &zf, null);
        var radii: [cluster_n_atoms]T = undefined;
        for (&radii, r) |*dst, ri| dst.* = @floatCast(ri);
        const atoms = types.AtomsGen(T){ .positions = &positions, .radii = &radii };
        const config = ConfigGen(T){ .n_points = 128 };
        const correction = BitmaskCorrectionGen(T){ .enabled = true, .coeff = @floatCast(default_bitmask_correction_coeff) };

        var expected = try Bitmask.calculateSasaWithCorrection(allocator, input, config, correction);
        defer expected.deinit();

        var with_lut_built = try Bitmask.calculateSasaAtomsWithCorrection(allocator, atoms, config, correction);
        defer with_lut_built.deinit();
        try std.testing.expectEqualSlices(T, expected.atom_areas, with_lut_built.atom_areas);
        try std.testing.expectEqual(expected.total_area, with_lut_built.total_area);

        var lut = try BitmaskLutGen(T).init(allocator, config.n_points);
        defer lut.deinit();
        var with_lut = try Bitmask.calculateSasaAtomsWithLutAndCorrection(allocator, atoms, config, &lut, correction);
        defer with_lut.deinit();
        try std.testing.expectEqualSlices(T, expected.atom_areas, with_lut.atom_areas);

        var parallel = try Bitmask.calculateSasaParallelAtomsWithCorrection(allocator, atoms, config, 4, correction);
        defer parallel.deinit();
        try std.testing.expectEqualSlices(T, expected.atom_areas, parallel.atom_areas);
    }

    // ztraj and the f64 C entry point use the non-generic f64 implementation;
    // ShrakeRupleyBitmaskGen(f64) must give the same areas.
    var reference = try calculateSasa(allocator, input, .{ .n_points = 128 });
    defer reference.deinit();
    var generic = try ShrakeRupleyBitmaskGen(f64).calculateSasaWithCorrection(allocator, input, .{ .n_points = 128 }, .{});
    defer generic.deinit();
    try std.testing.expectEqualSlices(f64, reference.atom_areas, generic.atom_areas);
}

test "bitmask Atoms entry points reject empty, non-finite and unsupported input" {
    const allocator = std.testing.allocator;
    const Bitmask = ShrakeRupleyBitmaskGen(f32);
    const nan = [_]types.Vec3f32{.{ .x = std.math.nan(f32), .y = 0, .z = 0 }};
    const one = [_]types.Vec3f32{.{ .x = 0, .y = 0, .z = 0 }};
    const radius = [_]f32{1.5};

    try std.testing.expectError(error.NoAtoms, Bitmask.calculateSasaAtomsWithCorrection(allocator, .{ .positions = &.{}, .radii = &.{} }, .{}, .{}));
    try std.testing.expectError(error.InvalidInput, Bitmask.calculateSasaAtomsWithCorrection(allocator, .{ .positions = &nan, .radii = &radius }, .{}, .{}));
    try std.testing.expectError(error.UnsupportedNPoints, Bitmask.calculateSasaParallelAtomsWithCorrection(allocator, .{ .positions = &one, .radii = &radius }, .{ .n_points = 5000 }, 2, .{}));
}
