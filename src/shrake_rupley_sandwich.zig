//! Shrake-Rupley with a bitmask lookup table used as a conservative filter
//! (`--bitmask=filter`): the areas of the plain kernel in `shrake_rupley.zig`.
//!
//! The table mode (`--bitmask=table`) snaps each neighbor direction to the center of an
//! octahedral grid cell, which shifts every occlusion cap by up to several
//! degrees and biases the total area. Here the table stores two masks per
//! (direction cell, cosine bin):
//!
//!   - `inner`: test points occluded for every direction in the cell and every
//!     threshold in the bin,
//!   - `outer`: test points occluded for at least one of them.
//!
//! Points in `inner` are cleared with a bitwise operation. Points in
//! `outer & ~inner` that are still visible are decided with the same distance
//! test as the plain kernel. The lookup-table resolution therefore changes
//! only the speed, never the result.

const std = @import("std");
const types = @import("types.zig");
const test_points = @import("test_points.zig");
const neighbor_list = @import("neighbor_list.zig");
const bitmask_lut = @import("bitmask_lut.zig");
const thread_pool = @import("thread_pool.zig");
const shrake_rupley = @import("shrake_rupley.zig");

const Allocator = std.mem.Allocator;
const AtomInput = types.AtomInput;
const max_words = bitmask_lut.max_words;

pub const Options = struct {
    /// Direction cells per axis of the octahedral grid. Must be even, so that
    /// the fold lines of the octahedral map run along cell edges and diagonals.
    /// Null picks a value for the number of test points (see `Shape.of`).
    dir_resolution: ?u32 = null,
    /// Number of cosine-threshold bins. Null picks a value likewise.
    angle_bins: ?u32 = null,
};

/// Table shape used when the options leave it open. The shape changes only the
/// speed: a finer table leaves fewer points for the distance test, but is
/// larger, and its size also grows with the number of test points. The values
/// are the fastest ones measured on large structures (f32, one thread).
pub const Shape = struct {
    dir_resolution: u32,
    angle_bins: u32,

    pub fn of(n_points: u32) Shape {
        return if (n_points <= 256)
            .{ .dir_resolution = 40, .angle_bins = 64 }
        else
            .{ .dir_resolution = 32, .angle_bins = 128 };
    }
};

pub fn SandwichLutGen(comptime T: type) type {
    const Vec = types.Vec3Gen(T);

    return struct {
        const Self = @This();

        /// Slack built into the masks for rounding: `angle_slack` (radians)
        /// widens each cell for directions binned next to a cell edge, and
        /// `cos_slack` is the threshold error the masks tolerate. The kernel
        /// bounds that error for every neighbor and bypasses the table where
        /// it would exceed `cos_slack` (see `atomSasa`).
        pub const angle_slack: T = if (T == f32) 1e-3 else 1e-6;
        pub const cos_slack: T = if (T == f32) 1e-3 else 1e-6;

        /// Masks as [dir][bin][inner words, outer words], followed by the two
        /// entries at `skip_offset` and `test_all_offset`.
        masks: []u64,
        /// Entry of a neighbor that occludes no point.
        skip_offset: u32,
        /// Entry of a neighbor the table cannot decide: every point is uncertain.
        test_all_offset: u32,
        points: []Vec,
        words: usize,
        n_points: u32,
        last_word_mask: u64,
        dir_resolution: u32,
        angle_bins: u32,
        allocator: Allocator,

        pub fn init(allocator: Allocator, n_points: u32, options: Options) !Self {
            if (!bitmask_lut.isSupportedNPoints(n_points)) return error.UnsupportedNPoints;
            const shape = Shape.of(n_points);
            const res = options.dir_resolution orelse shape.dir_resolution;
            const bins = options.angle_bins orelse shape.angle_bins;
            if (res < 2 or res % 2 != 0 or bins < 2) return error.InvalidInput;

            const words: usize = (n_points + 63) / 64;
            const last_bits = n_points % 64;
            const last_word_mask: u64 = if (last_bits == 0)
                std.math.maxInt(u64)
            else
                (@as(u64, 1) << @intCast(last_bits)) - 1;

            const points = try test_points.generateTestPointsGen(T).generate(allocator, n_points);
            errdefer allocator.free(points);

            const n_dirs: usize = @as(usize, res) * res;
            // Two extra entries let the kernel treat special neighbors without
            // branching: one that occludes nothing, and one whose points are all
            // uncertain.
            const skip_offset = n_dirs * bins * 2 * words;
            const test_all_offset = skip_offset + 2 * words;
            const masks = try allocator.alloc(u64, test_all_offset + 2 * words);
            errdefer allocator.free(masks);
            @memset(masks, 0);
            @memset(masks[test_all_offset + words ..], std.math.maxInt(u64));

            // Per test point: cosine of the smallest and of the largest angle
            // to any direction in the cell.
            const cos_near = try allocator.alloc(f64, n_points);
            defer allocator.free(cos_near);
            const cos_far = try allocator.alloc(f64, n_points);
            defer allocator.free(cos_far);

            for (0..res) |iy| {
                for (0..res) |ix| {
                    const center = decode(res, @as(f64, @floatFromInt(ix)) + 0.5, @as(f64, @floatFromInt(iy)) + 0.5);
                    var rho: f64 = 0.0;
                    inline for (.{ 0.0, 1.0 }) |oy| {
                        inline for (.{ 0.0, 1.0 }) |ox| {
                            const corner = decode(res, @as(f64, @floatFromInt(ix)) + ox, @as(f64, @floatFromInt(iy)) + oy);
                            rho = @max(rho, angleBetween(center, corner));
                        }
                    }
                    rho += angle_slack;

                    for (points, 0..) |p, k| {
                        const theta = angleBetween(center, .{ p.x, p.y, p.z });
                        cos_near[k] = @cos(@max(theta - rho, 0.0));
                        // No direction-independent guarantee once the far side wraps past the pole.
                        cos_far[k] = if (theta + rho >= std.math.pi) -std.math.inf(f64) else @cos(theta + rho);
                    }

                    // Both bounds grow with the bin index, so a point belongs to the
                    // masks of every bin up to a last one. Set its bit there, then
                    // carry the bits down to the lower bins.
                    const cell = masks[(iy * res + ix) * bins * 2 * words ..][0 .. bins * 2 * words];
                    for (0..n_points) |k| {
                        const bit = @as(u64, 1) << @intCast(k % 64);
                        if (lastBin(bins, cos_far[k], .inner)) |b| cell[b * 2 * words + k / 64] |= bit;
                        if (lastBin(bins, cos_near[k], .outer)) |b| cell[(b * 2 + 1) * words + k / 64] |= bit;
                    }
                    var b = bins - 1;
                    while (b > 0) : (b -= 1) {
                        for (0..2 * words) |w| cell[(b - 1) * 2 * words + w] |= cell[b * 2 * words + w];
                    }
                }
            }

            return .{
                .masks = masks,
                .skip_offset = @intCast(skip_offset),
                .test_all_offset = @intCast(test_all_offset),
                .points = points,
                .words = words,
                .n_points = n_points,
                .last_word_mask = last_word_mask,
                .dir_resolution = res,
                .angle_bins = bins,
                .allocator = allocator,
            };
        }

        pub fn deinit(self: *Self) void {
            self.allocator.free(self.masks);
            self.allocator.free(self.points);
        }

        const MaskKind = enum { inner, outer };

        /// Whether a test point with the given bound belongs to the mask of bin `b`.
        /// Bin b holds thresholds in [lo, hi); the end bins also take clamped values.
        fn inMask(bins: u32, b: u32, cos_bound: f64, kind: MaskKind) bool {
            const bins_f: f64 = @floatFromInt(bins);
            switch (kind) {
                .inner => {
                    const hi: f64 = if (b == bins - 1) std.math.inf(f64) else @as(f64, @floatFromInt(b + 1)) / bins_f * 2.0 - 1.0 + cos_slack;
                    return cos_bound >= hi;
                },
                .outer => {
                    const lo: f64 = if (b == 0) -std.math.inf(f64) else @as(f64, @floatFromInt(b)) / bins_f * 2.0 - 1.0 - cos_slack;
                    return cos_bound >= lo;
                },
            }
        }

        /// Largest bin whose mask holds the point, or null when none does.
        fn lastBin(bins: u32, cos_bound: f64, kind: MaskKind) ?u32 {
            if (!inMask(bins, 0, cos_bound, kind)) return null;
            const guess = (std.math.clamp(cos_bound, -1.0, 1.0) + 1.0) * 0.5 * @as(f64, @floatFromInt(bins));
            var b: u32 = @intFromFloat(@min(guess, @as(f64, @floatFromInt(bins - 1))));
            while (!inMask(bins, b, cos_bound, kind)) b -= 1;
            while (b + 1 < bins and inMask(bins, b + 1, cos_bound, kind)) b += 1;
            return b;
        }

        /// Unit vector at grid coordinates (gx, gy) in [0, res]².
        fn decode(res: u32, gx: f64, gy: f64) [3]f64 {
            const res_f: f64 = @floatFromInt(res);
            var u = gx / res_f * 2.0 - 1.0;
            var v = gy / res_f * 2.0 - 1.0;
            const zz = 1.0 - @abs(u) - @abs(v);
            if (zz < 0.0) {
                const u_sign: f64 = if (u >= 0.0) 1.0 else -1.0;
                const v_sign: f64 = if (v >= 0.0) 1.0 else -1.0;
                const u_abs = @abs(u);
                const v_abs = @abs(v);
                u = (1.0 - v_abs) * u_sign;
                v = (1.0 - u_abs) * v_sign;
            }
            const norm = @sqrt(u * u + v * v + zz * zz);
            return .{ u / norm, v / norm, zz / norm };
        }

        fn angleBetween(a: [3]f64, b: anytype) f64 {
            const bx: f64 = b[0];
            const by: f64 = b[1];
            const bz: f64 = b[2];
            const cx = a[1] * bz - a[2] * by;
            const cy = a[2] * bx - a[0] * bz;
            const cz = a[0] * by - a[1] * bx;
            return std.math.atan2(@sqrt(cx * cx + cy * cy + cz * cz), a[0] * bx + a[1] * by + a[2] * bz);
        }

        /// Direction cell of a (not necessarily unit) vector.
        pub inline fn dirBin(self: *const Self, x: T, y: T, z: T) usize {
            const inv_l1 = 1.0 / (@abs(x) + @abs(y) + @abs(z));
            var px = x * inv_l1;
            var py = y * inv_l1;
            if (z < 0.0) {
                const px_sign: T = if (px >= 0.0) 1.0 else -1.0;
                const py_sign: T = if (py >= 0.0) 1.0 else -1.0;
                const px_abs = @abs(px);
                const py_abs = @abs(py);
                px = (1.0 - py_abs) * px_sign;
                py = (1.0 - px_abs) * py_sign;
            }
            const res_f: T = @floatFromInt(self.dir_resolution);
            const fx = (px + 1.0) * 0.5 * res_f;
            const fy = (py + 1.0) * 0.5 * res_f;
            const ix: usize = @intFromFloat(@min(@max(fx, 0.0), res_f - 1.0));
            const iy: usize = @intFromFloat(@min(@max(fy, 0.0), res_f - 1.0));
            return iy * self.dir_resolution + ix;
        }

        /// `dirBin` for four vectors.
        pub inline fn dirBin4(self: *const Self, x: @Vector(4, T), y: @Vector(4, T), z: @Vector(4, T)) [4]usize {
            const V4 = @Vector(4, T);
            const ones: V4 = @splat(1.0);
            const zeros: V4 = @splat(0.0);
            const neg_ones: V4 = @splat(-1.0);
            const inv_l1 = ones / (@abs(x) + @abs(y) + @abs(z));
            const px0 = x * inv_l1;
            const py0 = y * inv_l1;
            const fold = z < zeros;
            const px = @select(T, fold, (ones - @abs(py0)) * @select(T, px0 >= zeros, ones, neg_ones), px0);
            const py = @select(T, fold, (ones - @abs(px0)) * @select(T, py0 >= zeros, ones, neg_ones), py0);
            const res_f: V4 = @splat(@floatFromInt(self.dir_resolution));
            const half: V4 = @splat(0.5);
            const fx = @min(@max((px + ones) * half * res_f, zeros), res_f - ones);
            const fy = @min(@max((py + ones) * half * res_f, zeros), res_f - ones);
            var out: [4]usize = undefined;
            inline for (0..4) |i| {
                out[i] = @as(usize, @intFromFloat(fy[i])) * self.dir_resolution + @as(usize, @intFromFloat(fx[i]));
            }
            return out;
        }

        /// `angleBin` for four thresholds.
        pub inline fn angleBin4(self: *const Self, cos_values: @Vector(4, T)) [4]usize {
            const V4 = @Vector(4, T);
            const bins_f: V4 = @splat(@floatFromInt(self.angle_bins));
            const f = (cos_values + @as(V4, @splat(1.0))) * @as(V4, @splat(0.5)) * bins_f;
            const clamped = @min(@max(f, @as(V4, @splat(0.0))), bins_f - @as(V4, @splat(1.0)));
            var out: [4]usize = undefined;
            inline for (0..4) |i| out[i] = @intFromFloat(clamped[i]);
            return out;
        }

        pub inline fn angleBin(self: *const Self, cos_value: T) usize {
            const bins_f: T = @floatFromInt(self.angle_bins);
            const f = (cos_value + 1.0) * 0.5 * bins_f;
            return @intFromFloat(@min(@max(f, 0.0), bins_f - 1.0));
        }
    };
}

pub fn ShrakeRupleySandwichGen(comptime T: type) type {
    const Vec = types.Vec3Gen(T);
    const Result = types.SasaResultGen(T);
    const Cfg = types.ConfigGen(T);
    const NList = neighbor_list.NeighborListGen(T);
    const Lut = SandwichLutGen(T);
    const Atoms = types.AtomsGen(T);
    const AtomsBuffer = types.AtomsBufferGen(T);

    return struct {
        const Self = @This();

        /// Work counters for one or more atoms (used by the tests and the benchmark).
        pub const Stats = struct {
            lookups: u64 = 0,
            distance_tests: u64 = 0,
        };

        /// What the rounding-error bound of `atomSasa` needs to know about the structure.
        pub const Rounding = struct {
            /// Largest absolute coordinate.
            max_coord: T,
            /// Largest solvent-expanded radius.
            max_radius: T,

            pub fn of(positions: []const Vec, radii: []const T, probe_radius: T) Rounding {
                var max_coord: T = 0.0;
                for (positions) |p| max_coord = @max(max_coord, @max(@abs(p.x), @max(@abs(p.y), @abs(p.z))));
                var max_radius: T = 0.0;
                for (radii) |r| max_radius = @max(max_radius, r + probe_radius);
                return .{ .max_coord = max_coord, .max_radius = max_radius };
            }
        };

        pub fn atomSasa(
            atom_idx: usize,
            positions: []const Vec,
            radii_with_probe_sq: []const T,
            atom_radius_probe: T,
            neighbors: []const u32,
            lut: *const Lut,
            rounding: Rounding,
            stats: ?*Stats,
        ) T {
            const surface_area = 4.0 * std.math.pi * atom_radius_probe * atom_radius_probe;
            if (neighbors.len == 0) return surface_area;

            const words = lut.words;
            const r_i = atom_radius_probe;
            const r_i_sq = r_i * r_i;
            const inv_two_r = 1.0 / (2.0 * r_i);
            const atom_pos = positions[atom_idx];
            const bins = lut.angle_bins;

            // The table may decide a point only where rounding cannot change the
            // answer. With D the distance to the neighbor, s its radius and M the
            // largest coordinate, rounding moves the cap threshold by at most
            //   eps * (2 * s * (M + r) + 5 * (r² + D² + s²)) / (r * D)
            // (the first term is the placement of the test point by the plain
            // kernel, the second the evaluation of the threshold and of the
            // squared distance). A neighbor for which this exceeds the slack built
            // into the table has every visible point tested instead. This is the
            // case for nearly coincident atoms and for coordinates so large that
            // their spacing approaches the interatomic distances.
            const eps = std.math.floatEps(T);
            const err_point = eps * 2.0 * rounding.max_radius * (rounding.max_coord + r_i);
            const err_quad = eps * 5.0;
            const err_budget = Lut.cos_slack * r_i;

            var visibility: [max_words]u64 = @splat(std.math.maxInt(u64));
            visibility[words - 1] &= lut.last_word_mask;

            // Neighbors are handled in chunks, each in two passes. The first pass
            // clears the surely occluded points of every neighbor with bitwise
            // operations only; the second decides the uncertain points that are
            // still visible. Doing all the cheap clearing first keeps the number
            // of distance tests independent of the neighbor order.
            const chunk_cap = 128;
            const V4 = @Vector(4, T);
            const skip = lut.skip_offset;
            const test_all = lut.test_all_offset;

            var start: usize = 0;
            while (start < neighbors.len) : (start += chunk_cap) {
                const chunk = neighbors[start..@min(start + chunk_cap, neighbors.len)];
                var offsets: [chunk_cap]u32 = undefined;

                var idx: usize = 0;
                while (idx + 4 <= chunk.len) : (idx += 4) {
                    var nx: [4]T = undefined;
                    var ny: [4]T = undefined;
                    var nz: [4]T = undefined;
                    var nr: [4]T = undefined;
                    inline for (0..4) |b| {
                        const j = chunk[idx + b];
                        nx[b] = positions[j].x;
                        ny[b] = positions[j].y;
                        nz[b] = positions[j].z;
                        nr[b] = radii_with_probe_sq[j];
                    }
                    const vx = @as(V4, nx) - @as(V4, @splat(atom_pos.x));
                    const vy = @as(V4, ny) - @as(V4, @splat(atom_pos.y));
                    const vz = @as(V4, nz) - @as(V4, @splat(atom_pos.z));
                    const dist_sq = vx * vx + vy * vy + vz * vz;
                    const dist = @sqrt(dist_sq);
                    const cos_threshold = (@as(V4, @splat(r_i_sq)) + dist_sq - @as(V4, nr)) * @as(V4, @splat(inv_two_r)) / dist;
                    const err = @as(V4, @splat(err_point)) + @as(V4, @splat(err_quad)) * (@as(V4, @splat(r_i_sq)) + dist_sq + @as(V4, nr));
                    const reliable = err <= @as(V4, @splat(err_budget)) * dist;
                    const dir_bins = lut.dirBin4(vx, vy, vz);
                    const angle_bins = lut.angleBin4(cos_threshold);

                    inline for (0..4) |b| {
                        const offset: u32 = if (!reliable[b])
                            test_all
                        else if (cos_threshold[b] >= 1.0 + Lut.cos_slack)
                            skip
                        else
                            @intCast((dir_bins[b] * bins + angle_bins[b]) * 2 * words);
                        offsets[idx + b] = offset;
                        for (0..words) |w| visibility[w] &= ~lut.masks[offset + w];
                    }
                }
                while (idx < chunk.len) : (idx += 1) {
                    const other = positions[chunk[idx]];
                    const dx = other.x - atom_pos.x;
                    const dy = other.y - atom_pos.y;
                    const dz = other.z - atom_pos.z;
                    const dist_sq = dx * dx + dy * dy + dz * dz;
                    const r_j_sq = radii_with_probe_sq[chunk[idx]];
                    const dist = @sqrt(dist_sq);
                    const cos_threshold = (r_i_sq + dist_sq - r_j_sq) * inv_two_r / dist;
                    const offset: u32 = if (!(err_point + err_quad * (r_i_sq + dist_sq + r_j_sq) <= err_budget * dist))
                        test_all
                    else if (cos_threshold >= 1.0 + Lut.cos_slack)
                        skip
                    else
                        @intCast((lut.dirBin(dx, dy, dz) * bins + lut.angleBin(cos_threshold)) * 2 * words);
                    offsets[idx] = offset;
                    for (0..words) |w| visibility[w] &= ~lut.masks[offset + w];
                }

                var any: u64 = 0;
                for (0..words) |w| any |= visibility[w];
                if (any == 0) return 0.0;

                // Few (neighbor, word) pairs have uncertain points left, and which
                // ones is hard to predict: collect them without branching first.
                var work: [chunk_cap * max_words]u16 = undefined;
                var n_work: usize = 0;
                for (offsets[0..chunk.len], 0..) |offset, k| {
                    for (0..words) |w| {
                        work[n_work] = @intCast(k * max_words + w);
                        n_work += @intFromBool(visibility[w] & lut.masks[offset + words + w] != 0);
                    }
                }
                if (stats) |s| s.lookups += chunk.len;

                // Expand them to (neighbor, point) pairs and run the distance
                // tests four at a time. A pair may name a point that an earlier
                // test of the same batch has cleared; testing it again is harmless.
                var pairs: [pair_cap + 4]u32 = undefined;
                var n_pairs: usize = 0;
                for (work[0..n_work]) |item| {
                    const k = item / max_words;
                    const w = item % max_words;
                    if (n_pairs + 64 > pair_cap) {
                        testPairs(pairs[0 .. n_pairs + 3], n_pairs, &visibility, chunk, positions, radii_with_probe_sq, atom_pos, r_i, lut.points);
                        if (stats) |s| s.distance_tests += n_pairs;
                        n_pairs = 0;
                    }
                    var rest = visibility[w] & lut.masks[offsets[k] + words + w];
                    const base: u32 = @intCast((k << 16) | (w * 64));
                    // Most words hold one or two candidates: emit those without
                    // branching on the count.
                    inline for (0..2) |_| {
                        pairs[n_pairs] = base | @ctz(rest);
                        n_pairs += @intFromBool(rest != 0);
                        rest &= rest -% 1;
                    }
                    while (rest != 0) : (rest &= rest - 1) {
                        pairs[n_pairs] = base | @ctz(rest);
                        n_pairs += 1;
                    }
                }
                if (n_pairs != 0) {
                    testPairs(pairs[0 .. n_pairs + 3], n_pairs, &visibility, chunk, positions, radii_with_probe_sq, atom_pos, r_i, lut.points);
                    if (stats) |s| s.distance_tests += n_pairs;
                }
            }

            var exposed: u32 = 0;
            for (0..words) |w| exposed += @popCount(visibility[w]);
            return surface_area * (@as(T, @floatFromInt(exposed)) / @as(T, @floatFromInt(lut.n_points)));
        }

        /// Largest number of pairs collected before they are tested.
        const pair_cap = 256;

        /// Clear from `visibility` the points that lie inside the neighbor sphere
        /// they are paired with, with the arithmetic of the plain kernel. A pair is
        /// (index into `chunk`) << 16 | (test point index). `pairs` extends three
        /// entries past the `n` valid ones, as room for padding.
        inline fn testPairs(
            pairs: []u32,
            n: usize,
            visibility: *[max_words]u64,
            chunk: []const u32,
            positions: []const Vec,
            radii_with_probe_sq: []const T,
            atom_pos: Vec,
            r_i: T,
            points: []const Vec,
        ) void {
            const V4 = @Vector(4, T);
            const padded = (n + 3) & ~@as(usize, 3);
            for (n..padded) |i| pairs[i] = pairs[n - 1];

            var i: usize = 0;
            while (i < padded) : (i += 4) {
                var px: [4]T = undefined;
                var py: [4]T = undefined;
                var pz: [4]T = undefined;
                var ox: [4]T = undefined;
                var oy: [4]T = undefined;
                var oz: [4]T = undefined;
                var rr: [4]T = undefined;
                inline for (0..4) |b| {
                    const pair = pairs[i + b];
                    const j = chunk[pair >> 16];
                    const p = points[pair & 0xffff];
                    px[b] = p.x;
                    py[b] = p.y;
                    pz[b] = p.z;
                    ox[b] = positions[j].x;
                    oy[b] = positions[j].y;
                    oz[b] = positions[j].z;
                    rr[b] = radii_with_probe_sq[j];
                }
                const ex = (@as(V4, @splat(atom_pos.x)) + @as(V4, px) * @as(V4, @splat(r_i))) - @as(V4, ox);
                const ey = (@as(V4, @splat(atom_pos.y)) + @as(V4, py) * @as(V4, @splat(r_i))) - @as(V4, oy);
                const ez = (@as(V4, @splat(atom_pos.z)) + @as(V4, pz) * @as(V4, @splat(r_i))) - @as(V4, oz);
                const buried = ex * ex + ey * ey + ez * ez < @as(V4, rr);
                inline for (0..4) |b| {
                    const point = pairs[i + b] & 0xffff;
                    const bit: u6 = @intCast(point & 63);
                    visibility[point >> 6] &= ~(@as(u64, @intFromBool(buried[b])) << bit);
                }
            }
        }

        const ParallelContext = struct {
            positions: []const Vec,
            radii: []const T,
            radii_with_probe_sq: []const T,
            neighbor_list_data: *const NList,
            probe_radius: T,
            atom_areas: []T,
            lut: *const Lut,
            rounding: Rounding,
        };

        fn parallelWorker(ctx: ParallelContext, chunk_start: usize, chunk_end: usize) f64 {
            var chunk_total: f64 = 0.0;
            for (chunk_start..chunk_end) |i| {
                const area = atomSasa(
                    i,
                    ctx.positions,
                    ctx.radii_with_probe_sq,
                    ctx.radii[i] + ctx.probe_radius,
                    ctx.neighbor_list_data.getNeighbors(i),
                    ctx.lut,
                    ctx.rounding,
                    null,
                );
                ctx.atom_areas[i] = area;
                chunk_total += area;
            }
            return chunk_total;
        }

        fn sumReducer(results: []const f64) f64 {
            var total: f64 = 0.0;
            for (results) |r| total += r;
            return total;
        }

        /// Calculate SASA. `n_threads` 1 runs on the calling thread, 0 uses every core.
        pub fn calculateSasa(
            allocator: Allocator,
            input: AtomInput,
            config: Cfg,
            n_threads: usize,
            options: Options,
            stats: ?*Stats,
        ) !Result {
            if (input.atomCount() == 0) return error.NoAtoms;
            try types.validateProbeRadius(T, config.probe_radius);
            try input.validateFiniteAndRange();

            var lut = try Lut.init(allocator, config.n_points, options);
            defer lut.deinit();
            var buffer = try AtomsBuffer.fromInput(allocator, input);
            defer buffer.deinit();
            return calculateSasaAtomsWithLut(allocator, buffer.atoms(), config, n_threads, &lut, stats);
        }

        pub fn calculateSasaAtomsWithLut(
            allocator: Allocator,
            atoms: Atoms,
            config: Cfg,
            n_threads: usize,
            lut: *const Lut,
            stats: ?*Stats,
        ) !Result {
            const n_atoms = atoms.atomCount();
            std.debug.assert(config.n_points == lut.n_points);
            const positions = atoms.positions;
            const radii = atoms.radii;

            var neighbor_list_data = try NList.initParallel(allocator, positions, radii, config.probe_radius, if (n_threads == 0) std.Thread.getCpuCount() catch 1 else n_threads);
            defer neighbor_list_data.deinit();

            const radii_with_probe_sq = try allocator.alloc(T, n_atoms);
            defer allocator.free(radii_with_probe_sq);
            for (0..n_atoms) |i| {
                const r_probe = radii[i] + config.probe_radius;
                radii_with_probe_sq[i] = r_probe * r_probe;
            }

            const atom_areas = try allocator.alloc(T, n_atoms);
            errdefer allocator.free(atom_areas);
            const rounding = Rounding.of(positions, radii, config.probe_radius);

            if (n_threads == 1 or stats != null) {
                var total_area: f64 = 0.0;
                for (0..n_atoms) |i| {
                    const area = atomSasa(
                        i,
                        positions,
                        radii_with_probe_sq,
                        radii[i] + config.probe_radius,
                        neighbor_list_data.getNeighbors(i),
                        lut,
                        rounding,
                        stats,
                    );
                    atom_areas[i] = area;
                    total_area += area;
                }
                return .{ .total_area = total_area, .atom_areas = atom_areas, .allocator = allocator };
            }

            const actual_threads = if (n_threads == 0) try std.Thread.getCpuCount() else n_threads;
            const total_area = try thread_pool.parallelFor(
                ParallelContext,
                f64,
                allocator,
                actual_threads,
                parallelWorker,
                .{
                    .positions = positions,
                    .radii = radii,
                    .radii_with_probe_sq = radii_with_probe_sq,
                    .neighbor_list_data = &neighbor_list_data,
                    .probe_radius = config.probe_radius,
                    .atom_areas = atom_areas,
                    .lut = lut,
                    .rounding = rounding,
                },
                n_atoms,
                @max(64, n_atoms / (actual_threads * 4)),
                sumReducer,
            );
            return .{ .total_area = total_area, .atom_areas = atom_areas, .allocator = allocator };
        }
    };
}

// =============================================================================
// Tests
// =============================================================================

const Scenario = struct {
    n_atoms: usize = 400,
    n_points: u32 = 128,
    seed: u64 = 0,
    /// Added to every coordinate.
    offset: f64 = 0.0,
    probe_radius: f64 = 1.4,
    radii: []const f64 = &.{ 1.1, 1.52, 1.55, 1.7, 1.8, 2.0 },
    /// Atoms per cubic angstrom.
    density: f64 = 0.08,
    /// When set, every second atom is a copy of the previous one (same
    /// radius), displaced by this distance in a random direction.
    pair_distance: ?f64 = null,
    options: Options = .{},
};

const TestCloud = struct {
    x: []f64,
    y: []f64,
    z: []f64,
    r: []f64,

    fn init(allocator: Allocator, scenario: Scenario) !TestCloud {
        var prng = std.Random.DefaultPrng.init(scenario.seed);
        const random = prng.random();
        const n = scenario.n_atoms;
        const side = std.math.cbrt(@as(f64, @floatFromInt(n)) / scenario.density);
        const cloud = TestCloud{
            .x = try allocator.alloc(f64, n),
            .y = try allocator.alloc(f64, n),
            .z = try allocator.alloc(f64, n),
            .r = try allocator.alloc(f64, n),
        };
        for (0..n) |i| {
            if (scenario.pair_distance != null and i % 2 == 1) {
                const d = scenario.pair_distance.?;
                var v = [3]f64{ random.floatNorm(f64), random.floatNorm(f64), random.floatNorm(f64) };
                const norm = @sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
                for (&v) |*c| c.* *= d / norm;
                cloud.x[i] = cloud.x[i - 1] + v[0];
                cloud.y[i] = cloud.y[i - 1] + v[1];
                cloud.z[i] = cloud.z[i - 1] + v[2];
                cloud.r[i] = cloud.r[i - 1];
                continue;
            }
            cloud.x[i] = scenario.offset + random.float(f64) * side;
            cloud.y[i] = scenario.offset + random.float(f64) * side;
            cloud.z[i] = scenario.offset + random.float(f64) * side;
            cloud.r[i] = scenario.radii[random.uintLessThan(usize, scenario.radii.len)];
        }
        return cloud;
    }

    fn deinit(self: TestCloud, allocator: Allocator) void {
        allocator.free(self.x);
        allocator.free(self.y);
        allocator.free(self.z);
        allocator.free(self.r);
    }

    fn input(self: TestCloud) AtomInput {
        return .{ .x = self.x, .y = self.y, .z = self.z, .r = self.r, .allocator = std.testing.allocator };
    }
};

/// Number of atoms whose area differs from the plain kernel's, sequential and parallel.
fn countMismatches(comptime T: type, scenario: Scenario) !usize {
    const allocator = std.testing.allocator;
    const cloud = try TestCloud.init(allocator, scenario);
    defer cloud.deinit(allocator);

    const config = types.ConfigGen(T){ .n_points = scenario.n_points, .probe_radius = @floatCast(scenario.probe_radius) };
    var plain = try shrake_rupley.ShrakeRupleyGen(T).calculateSasa(allocator, cloud.input(), config);
    defer plain.deinit();

    const Sandwich = ShrakeRupleySandwichGen(T);
    var stats = Sandwich.Stats{};
    var seq = try Sandwich.calculateSasa(allocator, cloud.input(), config, 1, scenario.options, &stats);
    defer seq.deinit();
    var par = try Sandwich.calculateSasa(allocator, cloud.input(), config, 4, scenario.options, null);
    defer par.deinit();

    var mismatches: usize = 0;
    for (plain.atom_areas, seq.atom_areas, par.atom_areas) |e, s, p| {
        if (e != s or e != p) mismatches += 1;
    }
    return mismatches;
}

fn expectSameAsPlain(comptime T: type, scenario: Scenario) !void {
    try std.testing.expectEqual(@as(usize, 0), try countMismatches(T, scenario));
}

test "sandwich bitmask matches the plain kernel for nearly coincident atoms" {
    // The cap threshold of a twin atom is ill-conditioned: its rounding error
    // grows as 1 / distance. Such neighbors must bypass the table.
    for ([_]f64{ 1e-2, 1e-4, 1e-5, 1e-6, 1e-7, 1e-9, 1e-11 }, 0..) |distance, seed| {
        try expectSameAsPlain(f32, .{ .pair_distance = distance, .seed = seed });
        try expectSameAsPlain(f64, .{ .pair_distance = distance, .seed = seed });
    }
}

test "sandwich bitmask matches the plain kernel at coordinates with coarse f32 spacing" {
    for ([_]f64{ 1e4, 1e5, 1e6 }, 0..) |offset, seed| {
        try expectSameAsPlain(f32, .{ .offset = offset, .seed = seed });
        try expectSameAsPlain(f32, .{ .offset = offset, .seed = seed, .pair_distance = 1e-4 });
        try expectSameAsPlain(f64, .{ .offset = offset, .seed = seed });
    }
}

test "sandwich bitmask matches the plain kernel for unusual radii, probes and densities" {
    const odd_radii = [_]f64{ 0.05, 0.3, 1.5, 4.0, 8.0 };
    inline for (.{ f32, f64 }) |T| {
        for ([_]f64{ 1e-3, 0.1, 5.0, 10.0 }) |probe| {
            try expectSameAsPlain(T, .{ .probe_radius = probe });
        }
        try expectSameAsPlain(T, .{ .radii = &odd_radii });
        // More neighbors than one chunk of the kernel holds.
        try expectSameAsPlain(T, .{ .density = 1.0, .n_atoms = 1500 });
    }
}

test "sandwich bitmask gives the areas of the plain kernel" {
    for ([_]u32{ 1, 20, 64, 100, 128, 500, 1024 }, 0..) |n_points, seed| {
        try expectSameAsPlain(f64, .{ .n_points = n_points, .seed = seed });
        try expectSameAsPlain(f32, .{ .n_points = n_points, .seed = seed });
    }
}

test "sandwich bitmask result does not depend on the table resolution" {
    const resolutions = [_]Options{
        .{ .dir_resolution = 2, .angle_bins = 2 },
        .{ .dir_resolution = 8, .angle_bins = 16 },
        .{ .dir_resolution = 48, .angle_bins = 256 },
    };
    for (resolutions) |options| {
        try expectSameAsPlain(f64, .{ .n_atoms = 300, .seed = 7, .options = options });
        try expectSameAsPlain(f32, .{ .n_atoms = 300, .seed = 7, .options = options });
    }
}

test "sandwich bitmask matches the plain kernel far from the origin" {
    try expectSameAsPlain(f64, .{ .n_atoms = 300, .seed = 11, .offset = 5000.0 });
    try expectSameAsPlain(f32, .{ .n_atoms = 300, .seed = 11, .offset = 5000.0 });
}

test "sandwich table: cell radius bounds every direction of the cell" {
    const allocator = std.testing.allocator;
    const Lut = SandwichLutGen(f64);
    var lut = try Lut.init(allocator, 64, .{});
    defer lut.deinit();

    var prng = std.Random.DefaultPrng.init(3);
    const random = prng.random();
    const res = lut.dir_resolution;
    for (0..200_000) |_| {
        const x = random.floatNorm(f64);
        const y = random.floatNorm(f64);
        const z = random.floatNorm(f64);
        const bin = lut.dirBin(x, y, z);
        const ix = bin % res;
        const iy = bin / res;
        const center = Lut.decode(res, @as(f64, @floatFromInt(ix)) + 0.5, @as(f64, @floatFromInt(iy)) + 0.5);
        var rho: f64 = 0.0;
        for ([_]f64{ 0.0, 1.0 }) |oy| {
            for ([_]f64{ 0.0, 1.0 }) |ox| {
                const corner = Lut.decode(res, @as(f64, @floatFromInt(ix)) + ox, @as(f64, @floatFromInt(iy)) + oy);
                rho = @max(rho, Lut.angleBetween(center, corner));
            }
        }
        try std.testing.expect(Lut.angleBetween(center, .{ x, y, z }) <= rho + 1e-12);
    }
}

test "sandwich table: lastBin agrees with the mask condition of every bin" {
    const Lut = SandwichLutGen(f32);
    var prng = std.Random.DefaultPrng.init(5);
    const random = prng.random();
    for ([_]u32{ 2, 3, 64, 128, 255 }) |bins| {
        for (0..2000) |i| {
            const bound: f64 = switch (i) {
                0 => -std.math.inf(f64),
                1 => -1.0,
                2 => 1.0,
                else => random.float(f64) * 2.2 - 1.1,
            };
            for ([_]Lut.MaskKind{ .inner, .outer }) |kind| {
                const last = Lut.lastBin(bins, bound, kind);
                for (0..bins) |b| {
                    const expected = if (last) |l| b <= l else false;
                    try std.testing.expectEqual(expected, Lut.inMask(bins, @intCast(b), bound, kind));
                }
            }
        }
    }
}

test "sandwich table rejects unsupported parameters" {
    const allocator = std.testing.allocator;
    const Lut = SandwichLutGen(f64);
    try std.testing.expectError(error.UnsupportedNPoints, Lut.init(allocator, 0, .{}));
    try std.testing.expectError(error.InvalidInput, Lut.init(allocator, 64, .{ .dir_resolution = 23 }));
    try std.testing.expectError(error.InvalidInput, Lut.init(allocator, 64, .{ .angle_bins = 1 }));
}
