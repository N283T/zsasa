//! mmCIF Parser for extracting atom_site data.
//!
//! This module provides a simplified mmCIF parser focused on extracting
//! atom coordinates from the _atom_site category for SASA calculation.
//!
//! ## Extracted Fields
//!
//! Required:
//! - Cartn_x, Cartn_y, Cartn_z: Cartesian coordinates
//! - type_symbol: Element symbol (for atomic number)
//!
//! Optional (for classification):
//! - label_atom_id / auth_atom_id: Atom name (e.g., CA, CB)
//! - label_comp_id / auth_comp_id: Residue name (e.g., ALA, GLY)
//! - group_PDB: Record type (ATOM/HETATM)
//! - label_alt_id: Alternate location indicator
//!
//! ## Usage
//!
//! ```zig
//! const parser = @import("mmcif_parser.zig");
//!
//! var mmcif = parser.MmcifParser.init(allocator);
//! // Note: Parser itself has no deinit - only the result needs cleanup
//!
//! const input = try mmcif.parseFile("structure.cif");
//! defer input.deinit();
//! ```

const std = @import("std");
const Allocator = std.mem.Allocator;
const cif = @import("cif_tokenizer.zig");
const elem = @import("element.zig");
const input_io = @import("input_io.zig");
const mmap_reader = @import("mmap_reader.zig");
const compressed = @import("compressed.zig");
const types = @import("types.zig");
const AtomInput = types.AtomInput;
const ccd_parser = @import("ccd_parser.zig");
const altloc = @import("altloc.zig");
pub const InputIoMode = input_io.InputIoMode;

/// Error types for mmCIF parsing
pub const ParseError = error{
    /// No atom_site loop found in the file
    NoAtomSiteLoop,
    /// Missing required coordinate field (Cartn_x, Cartn_y, or Cartn_z)
    MissingCoordinateField,
    /// Invalid coordinate value (not a valid number)
    InvalidCoordinate,
    /// A non-blank altLoc was encountered while altLoc mode is `none`
    UnexpectedAltLoc,
    /// The _atom_site data contains an unterminated quoted string or text block
    MalformedAtomSite,
    /// The last _atom_site row has fewer values than the loop has columns
    /// (the file is truncated)
    TruncatedAtomSite,
};

pub const AltLocMode = altloc.AltLocMode;
pub const AltLocSetting = altloc.AltLocSetting;
pub const parseAltLocSetting = altloc.parseSetting;

/// Column indices for atom_site fields
const AtomSiteColumns = struct {
    cartn_x: ?usize = null,
    cartn_y: ?usize = null,
    cartn_z: ?usize = null,
    type_symbol: ?usize = null,
    label_atom_id: ?usize = null,
    auth_atom_id: ?usize = null,
    label_comp_id: ?usize = null,
    auth_comp_id: ?usize = null,
    label_asym_id: ?usize = null,
    auth_asym_id: ?usize = null,
    label_seq_id: ?usize = null,
    auth_seq_id: ?usize = null,
    pdbx_pdb_ins_code: ?usize = null,
    group_pdb: ?usize = null,
    label_alt_id: ?usize = null,
    occupancy: ?usize = null,
    pdbx_pdb_model_num: ?usize = null,

    /// Check if required coordinate fields are present
    fn hasRequiredFields(self: AtomSiteColumns) bool {
        return self.cartn_x != null and self.cartn_y != null and self.cartn_z != null;
    }

    /// Get atom name column (prefer label over auth)
    fn getAtomNameCol(self: AtomSiteColumns) ?usize {
        return self.label_atom_id orelse self.auth_atom_id;
    }

    /// Get residue name column (prefer label over auth)
    fn getResNameCol(self: AtomSiteColumns) ?usize {
        return self.label_comp_id orelse self.auth_comp_id;
    }

    /// Get chain ID column (prefer label over auth by default)
    fn getChainCol(self: AtomSiteColumns, use_auth: bool) ?usize {
        if (use_auth) {
            return self.auth_asym_id orelse self.label_asym_id;
        }
        return self.label_asym_id orelse self.auth_asym_id;
    }

    /// Get insertion code column
    fn getInsCodeCol(self: AtomSiteColumns) ?usize {
        return self.pdbx_pdb_ins_code;
    }
};

/// mmCIF Parser
pub const MmcifParser = struct {
    allocator: Allocator,
    /// Filter to include only ATOM records (exclude HETATM)
    /// Default: true (matches FreeSASA/RustSASA behavior)
    atom_only: bool = true,
    /// Skip hydrogen atoms
    /// Default: true (matches FreeSASA/RustSASA behavior)
    skip_hydrogens: bool = true,
    /// Select alternate locations according to `alt_loc_mode`. When false,
    /// every alternate is kept (`alt_loc_mode = .none` still rejects them).
    first_alt_loc_only: bool = true,
    /// Alternate-location handling policy for mmCIF atom_site rows.
    alt_loc_mode: AltLocMode = .auto,
    /// Selected altLoc ID when `alt_loc_mode == .selected`.
    alt_loc_id: u8 = 'A',
    /// Model number to extract (null = first model or all)
    model_num: ?u32 = null,
    /// Read only the model of the first `_atom_site` row, whatever its number.
    /// Files without `pdbx_PDB_model_num` are read in full.
    first_model_only: bool = false,
    /// Chain IDs to include (null = all chains)
    chain_filter: ?[]const []const u8 = null,
    /// Optional output for callers that keep hydrogens (`skip_hydrogens = false`)
    /// but need to know which atoms they are. When set, `parse` replaces the
    /// list contents with one flag per returned atom: true for the atoms that
    /// `skip_hydrogens` would drop (hydrogen and deuterium). The list is owned
    /// by the caller and grown with the parser's allocator.
    hydrogen_flags: ?*std.ArrayListUnmanaged(bool) = null,
    /// Set `AtomInput.source_row`: the index of the `_atom_site` row each
    /// atom was read from, counting every row of the loop.
    record_source_rows: bool = false,
    /// Use auth_asym_id instead of label_asym_id for chain, and auth_seq_id
    /// instead of label_seq_id for residue numbers
    use_auth_chain: bool = false,
    /// Parse inline CCD data from `_chem_comp_atom`/`_chem_comp_bond` loops.
    /// Disable this when the caller will not use inline CCD resources.
    parse_inline_ccd: bool = true,
    /// Inline CCD data parsed from `_chem_comp_atom`/`_chem_comp_bond` loops
    inline_ccd: ?ccd_parser.ComponentDict = null,

    pub fn init(allocator: Allocator) MmcifParser {
        return .{ .allocator = allocator };
    }

    /// Return a pointer to the inline CCD data, or null if none was parsed.
    pub fn getInlineCcd(self: *MmcifParser) ?*ccd_parser.ComponentDict {
        if (self.inline_ccd != null) return &self.inline_ccd.?;
        return null;
    }

    /// Move inline CCD data out of the parser. The caller owns the returned
    /// dictionary and must call `.deinit()` on it.
    pub fn takeInlineCcd(self: *MmcifParser) ?ccd_parser.ComponentDict {
        const dict = self.inline_ccd;
        self.inline_ccd = null;
        return dict;
    }

    /// Clean up inline CCD data. Must be called before the parser goes out of
    /// scope when `parse()` has been called and `getInlineCcd()` is non-null.
    pub fn deinitCcd(self: *MmcifParser) void {
        if (self.inline_ccd) |*dict| {
            dict.deinit();
            self.inline_ccd = null;
        }
    }

    /// Parse mmCIF from a string
    pub fn parse(self: *MmcifParser, source: []const u8) !AtomInput {
        self.deinitCcd();

        // First pass: extract any inline CCD data (_chem_comp_atom / _chem_comp_bond)
        // only when the caller can use it. Most protein-only batch workflows do
        // not need this full-file scan.
        if (self.parse_inline_ccd and hasInlineCcdAtomTag(source)) {
            var ccd_dict = try ccd_parser.parseCcdData(self.allocator, source, null);
            if (ccd_dict.count() == 0) {
                ccd_dict.deinit();
                self.inline_ccd = null;
            } else {
                self.inline_ccd = ccd_dict;
            }
        } else {
            self.inline_ccd = null;
        }

        // Second pass: parse _atom_site loop for coordinates
        var tokenizer = cif.Tokenizer.init(source);

        // Skip to atom_site loop
        const loop_info = self.findAtomSiteLoop(&tokenizer) catch |err| {
            // Clean up CCD data on failure
            self.deinitCcd();
            return err;
        };

        if (!loop_info.columns.hasRequiredFields()) {
            self.deinitCcd();
            return ParseError.MissingCoordinateField;
        }

        // Parse atom data
        return self.parseAtomData(&tokenizer, loop_info.columns, loop_info.num_cols, loop_info.pairs) catch |err| {
            self.deinitCcd();
            return err;
        };
    }

    /// Parse mmCIF from a file (handles plain, .gz, and .zst compressed)
    pub fn parseFile(self: *MmcifParser, io: std.Io, path: []const u8) !AtomInput {
        return self.parseFileWithInputIo(io, path, .auto);
    }

    pub fn parseFileWithInputIo(self: *MmcifParser, io: std.Io, path: []const u8, input_io_mode: InputIoMode) !AtomInput {
        if (compressed.isCompressed(path)) {
            const data = try compressed.read(self.allocator, path);
            defer self.allocator.free(data);
            return self.parse(data);
        }
        switch (input_io_mode.resolve(.mmap)) {
            .mmap => {
                const mapped = try mmap_reader.mmapFile(self.allocator, io, path);
                defer mapped.deinit();
                return self.parse(mapped.data);
            },
            .read => {
                const data = try mmap_reader.readFileOnce(self.allocator, io, path);
                defer self.allocator.free(data);
                return self.parse(data);
            },
            .auto => unreachable,
        }
    }

    /// Result from findAtomSiteLoop containing columns and their count
    const LoopInfo = struct {
        columns: AtomSiteColumns,
        num_cols: usize,
        /// The `_atom_site.*` items are written as tag/value pairs (a single
        /// atom without `loop_`); the tokenizer is positioned at the first tag.
        pairs: bool = false,
    };

    /// Find the atom_site loop and return column indices
    fn findAtomSiteLoop(self: *MmcifParser, tokenizer: *cif.Tokenizer) !LoopInfo {
        _ = self;
        var columns = AtomSiteColumns{};
        var in_atom_site_loop = false;
        var col_index: usize = 0;
        // True from `loop_` until the first value: the following tags are a loop header
        var in_loop_header = false;
        // `_atom_site.*` items written as tag/value pairs, and where the first one starts
        var pairs = false;
        var pairs_start: ?struct { pos: usize, line: usize, col: usize } = null;

        while (true) {
            // Before the atom_site items, values only end a loop header, so
            // a run of plain values is skipped as a whole
            if (!in_atom_site_loop) {
                var skipped: [32][]const u8 = undefined;
                while (true) {
                    const n = tokenizer.nextPlainValues(&skipped);
                    if (n != 0) in_loop_header = false;
                    if (n < skipped.len) break;
                }
            }

            // Save position before reading token
            const saved_pos = tokenizer.pos;
            const saved_line = tokenizer.line;
            const saved_col = tokenizer.col;

            const token = tokenizer.next();

            switch (token) {
                .eof => {
                    if (in_atom_site_loop and columns.hasRequiredFields()) {
                        return finishAtomSiteHeader(tokenizer, columns, col_index, pairs, pairs_start, saved_pos, saved_line, saved_col, false);
                    }
                    return ParseError.NoAtomSiteLoop;
                },
                .loop => {
                    if (pairs and columns.hasRequiredFields()) {
                        return finishAtomSiteHeader(tokenizer, columns, col_index, pairs, pairs_start, saved_pos, saved_line, saved_col, true);
                    }
                    // Start of a new loop - reset state
                    in_loop_header = true;
                    pairs = false;
                    pairs_start = null;
                    in_atom_site_loop = false;
                    col_index = 0;
                    columns = AtomSiteColumns{};
                },
                .tag => |tag| {
                    if (startsWithIgnoreCase(tag, "_atom_site.")) {
                        if (!in_atom_site_loop) {
                            pairs = !in_loop_header;
                            if (pairs) pairs_start = .{ .pos = saved_pos, .line = saved_line, .col = saved_col };
                        }
                        in_atom_site_loop = true;
                        const field = tag["_atom_site.".len..];

                        // Map field names to column indices (case-insensitive)
                        if (eqlIgnoreCase(field, "Cartn_x")) {
                            columns.cartn_x = col_index;
                        } else if (eqlIgnoreCase(field, "Cartn_y")) {
                            columns.cartn_y = col_index;
                        } else if (eqlIgnoreCase(field, "Cartn_z")) {
                            columns.cartn_z = col_index;
                        } else if (eqlIgnoreCase(field, "type_symbol")) {
                            columns.type_symbol = col_index;
                        } else if (eqlIgnoreCase(field, "label_atom_id")) {
                            columns.label_atom_id = col_index;
                        } else if (eqlIgnoreCase(field, "auth_atom_id")) {
                            columns.auth_atom_id = col_index;
                        } else if (eqlIgnoreCase(field, "label_comp_id")) {
                            columns.label_comp_id = col_index;
                        } else if (eqlIgnoreCase(field, "auth_comp_id")) {
                            columns.auth_comp_id = col_index;
                        } else if (eqlIgnoreCase(field, "label_asym_id")) {
                            columns.label_asym_id = col_index;
                        } else if (eqlIgnoreCase(field, "auth_asym_id")) {
                            columns.auth_asym_id = col_index;
                        } else if (eqlIgnoreCase(field, "label_seq_id")) {
                            columns.label_seq_id = col_index;
                        } else if (eqlIgnoreCase(field, "auth_seq_id")) {
                            columns.auth_seq_id = col_index;
                        } else if (eqlIgnoreCase(field, "pdbx_PDB_ins_code")) {
                            columns.pdbx_pdb_ins_code = col_index;
                        } else if (eqlIgnoreCase(field, "group_PDB")) {
                            columns.group_pdb = col_index;
                        } else if (eqlIgnoreCase(field, "label_alt_id")) {
                            columns.label_alt_id = col_index;
                        } else if (eqlIgnoreCase(field, "occupancy")) {
                            columns.occupancy = col_index;
                        } else if (eqlIgnoreCase(field, "pdbx_PDB_model_num")) {
                            columns.pdbx_pdb_model_num = col_index;
                        }

                        col_index += 1;
                    } else if (in_atom_site_loop) {
                        // New category tag - we're done with atom_site
                        // Restore position so parseAtomData doesn't miss this
                        return finishAtomSiteHeader(tokenizer, columns, col_index, pairs, pairs_start, saved_pos, saved_line, saved_col, true);
                    }
                },
                .value => {
                    if (in_atom_site_loop and pairs) continue;
                    in_loop_header = false;
                    if (in_atom_site_loop) {
                        // We've hit values - columns are complete
                        // Restore position so parseAtomData reads from the first value
                        tokenizer.pos = saved_pos;
                        tokenizer.line = saved_line;
                        tokenizer.col = saved_col;
                        return LoopInfo{ .columns = columns, .num_cols = col_index };
                    }
                },
                .data_block => {
                    // New data block - if we were in atom_site, we're done
                    if (in_atom_site_loop and columns.hasRequiredFields()) {
                        return finishAtomSiteHeader(tokenizer, columns, col_index, pairs, pairs_start, saved_pos, saved_line, saved_col, true);
                    }
                },
                else => {},
            }
        }
    }

    /// Build the result of `findAtomSiteLoop`. The tokenizer is left at the
    /// token that ended the header (`restore`), or, for `_atom_site` items
    /// written as tag/value pairs, at the first of those tags.
    fn finishAtomSiteHeader(
        tokenizer: *cif.Tokenizer,
        columns: AtomSiteColumns,
        num_cols: usize,
        pairs: bool,
        pairs_start: anytype,
        pos: usize,
        line: usize,
        col: usize,
        restore: bool,
    ) LoopInfo {
        if (pairs) {
            const start = pairs_start.?;
            tokenizer.pos = start.pos;
            tokenizer.line = start.line;
            tokenizer.col = start.col;
        } else if (restore) {
            tokenizer.pos = pos;
            tokenizer.line = line;
            tokenizer.col = col;
        }
        return .{ .columns = columns, .num_cols = num_cols, .pairs = pairs };
    }

    /// Parse atom data from the loop values
    fn parseAtomData(
        self: *MmcifParser,
        tokenizer: *cif.Tokenizer,
        columns: AtomSiteColumns,
        num_cols: usize,
        pairs: bool,
    ) !AtomInput {
        // Dynamic arrays for collecting data
        var x_list = std.ArrayListUnmanaged(f64).empty;
        defer x_list.deinit(self.allocator);
        var y_list = std.ArrayListUnmanaged(f64).empty;
        defer y_list.deinit(self.allocator);
        var z_list = std.ArrayListUnmanaged(f64).empty;
        defer z_list.deinit(self.allocator);
        var r_list = std.ArrayListUnmanaged(f64).empty;
        defer r_list.deinit(self.allocator);
        var residue_list = std.ArrayListUnmanaged(types.FixedString5).empty;
        defer residue_list.deinit(self.allocator);
        var atom_name_list = std.ArrayListUnmanaged(types.FixedString4).empty;
        defer atom_name_list.deinit(self.allocator);
        var element_list = std.ArrayListUnmanaged(u8).empty;
        defer element_list.deinit(self.allocator);
        var chain_id_list = std.ArrayListUnmanaged(types.FixedString4).empty;
        defer chain_id_list.deinit(self.allocator);
        var chain_id_full_list = std.ArrayListUnmanaged([]const u8).empty;
        defer chain_id_full_list.deinit(self.allocator);
        errdefer freeStringItems(self.allocator, chain_id_full_list.items);
        var has_extended_chain = false;
        var residue_num_list = std.ArrayListUnmanaged(i32).empty;
        defer residue_num_list.deinit(self.allocator);
        var insertion_code_list = std.ArrayListUnmanaged(types.FixedString4).empty;
        defer insertion_code_list.deinit(self.allocator);
        var source_row_list = std.ArrayListUnmanaged(u32).empty;
        defer source_row_list.deinit(self.allocator);
        var atom_records = std.ArrayListUnmanaged(AtomRecord).empty;
        defer atom_records.deinit(self.allocator);
        var has_non_blank_alt_loc = false;
        var first_model: ?[]const u8 = null;
        if (self.hydrogen_flags) |flags| flags.clearRetainingCapacity();

        // Buffer for current row values
        var row_values = try self.allocator.alloc([]const u8, num_cols);
        defer self.allocator.free(row_values);
        const estimated_rows = estimateAtomSiteRows(tokenizer.source.len - tokenizer.pos, num_cols);
        try atom_records.ensureTotalCapacity(self.allocator, estimated_rows);

        var col: usize = 0;
        var row_index: usize = 0;

        // We need to re-read from the beginning of values since findAtomSiteLoop
        // consumed the first value. Let's backtrack by using a separate tokenizer
        // Actually, we should handle this differently - the tokenizer already consumed one value
        // For now, let's read values one by one

        while (true) {
            // Nearly every token of the loop is an unquoted value
            const n_plain = tokenizer.nextPlainValues(row_values[col..]);
            col += n_plain;
            if (n_plain == 0) {
                row_values[col] = switch (tokenizer.next()) {
                    .value => |value| value,
                    // End of atom_site data
                    .eof, .loop, .data_block => break,
                    .tag => |tag| {
                        // The items of a single atom written without loop_ are
                        // tag/value pairs; any other tag is a new category
                        if (pairs and startsWithIgnoreCase(tag, "_atom_site.")) continue;
                        break;
                    },
                    .err => return ParseError.MalformedAtomSite,
                    else => continue,
                };
                col += 1;
            }

            if (col >= num_cols) {
                // Complete row - process it
                const in_wanted_model = !self.first_model_only or isFirstModelRow(row_values, columns, &first_model);
                const should_include = in_wanted_model and try self.shouldIncludeAtom(row_values, columns);

                if (should_include) {
                    var atom = try self.atomRecordFromRow(row_values, columns);
                    atom.source_row = std.math.cast(u32, row_index) orelse return ParseError.MalformedAtomSite;
                    if (self.alt_loc_mode == .none and atom.alt_loc != ' ') {
                        return ParseError.UnexpectedAltLoc;
                    }
                    has_non_blank_alt_loc = has_non_blank_alt_loc or atom.alt_loc != ' ';
                    try atom_records.append(self.allocator, atom);
                }

                col = 0;
                row_index += 1;
            }
        }
        // A row cut short by the end of the data means the file is truncated
        if (col != 0) return ParseError.TruncatedAtomSite;

        const max_output_atoms = atom_records.items.len;
        try x_list.ensureTotalCapacity(self.allocator, max_output_atoms);
        try y_list.ensureTotalCapacity(self.allocator, max_output_atoms);
        try z_list.ensureTotalCapacity(self.allocator, max_output_atoms);
        try r_list.ensureTotalCapacity(self.allocator, max_output_atoms);
        try residue_list.ensureTotalCapacity(self.allocator, max_output_atoms);
        try atom_name_list.ensureTotalCapacity(self.allocator, max_output_atoms);
        try element_list.ensureTotalCapacity(self.allocator, max_output_atoms);
        try chain_id_list.ensureTotalCapacity(self.allocator, max_output_atoms);
        try residue_num_list.ensureTotalCapacity(self.allocator, max_output_atoms);
        try insertion_code_list.ensureTotalCapacity(self.allocator, max_output_atoms);
        if (self.record_source_rows) try source_row_list.ensureTotalCapacity(self.allocator, max_output_atoms);

        const keep = if (has_non_blank_alt_loc) try self.resolveAltLocs(atom_records.items) else null;
        defer if (keep) |flags| self.allocator.free(flags);

        for (atom_records.items, 0..) |atom, i| {
            if (keep) |flags| {
                if (!flags[i]) continue;
            }

            try x_list.append(self.allocator, atom.x);
            try y_list.append(self.allocator, atom.y);
            try z_list.append(self.allocator, atom.z);
            try r_list.append(self.allocator, atom.radius);
            try element_list.append(self.allocator, atom.element.atomicNumber());
            try residue_list.append(self.allocator, types.FixedString5.fromSlice(atom.residue));
            try atom_name_list.append(self.allocator, types.FixedString4.fromSlice(atom.atom_name));
            try chain_id_list.append(self.allocator, types.FixedString4.fromSlice(atom.chain_id));
            if (!has_extended_chain and atom.chain_id.len > 4) {
                try chain_id_full_list.ensureTotalCapacity(self.allocator, max_output_atoms);
                for (chain_id_list.items[0 .. chain_id_list.items.len - 1]) |chain_id| {
                    chain_id_full_list.appendAssumeCapacity(try self.allocator.dupe(u8, chain_id.slice()));
                }
                has_extended_chain = true;
            }
            if (has_extended_chain) {
                chain_id_full_list.appendAssumeCapacity(try self.allocator.dupe(u8, atom.chain_id));
            }
            try residue_num_list.append(self.allocator, atom.residue_num);
            try insertion_code_list.append(self.allocator, types.FixedString4.fromSlice(atom.insertion_code));
            if (self.hydrogen_flags) |flags| try flags.append(self.allocator, atom.is_hydrogen);
            if (self.record_source_rows) source_row_list.appendAssumeCapacity(atom.source_row);
        }

        // Convert to AtomInput
        const n = x_list.items.len;
        if (n == 0) {
            return ParseError.NoAtomSiteLoop;
        }

        const x = try x_list.toOwnedSlice(self.allocator);
        errdefer self.allocator.free(x);
        const y = try y_list.toOwnedSlice(self.allocator);
        errdefer self.allocator.free(y);
        const z = try z_list.toOwnedSlice(self.allocator);
        errdefer self.allocator.free(z);
        const r = try r_list.toOwnedSlice(self.allocator);
        errdefer self.allocator.free(r);
        const residue = try residue_list.toOwnedSlice(self.allocator);
        errdefer self.allocator.free(residue);
        const atom_name = try atom_name_list.toOwnedSlice(self.allocator);
        errdefer self.allocator.free(atom_name);
        const element = try element_list.toOwnedSlice(self.allocator);
        errdefer self.allocator.free(element);
        const chain_id = try chain_id_list.toOwnedSlice(self.allocator);
        errdefer self.allocator.free(chain_id);
        const chain_id_full: ?[]const []const u8 = if (has_extended_chain)
            try chain_id_full_list.toOwnedSlice(self.allocator)
        else
            null;
        errdefer if (chain_id_full) |chains| {
            freeStringItems(self.allocator, chains);
            self.allocator.free(chains);
        };
        const residue_num = try residue_num_list.toOwnedSlice(self.allocator);
        errdefer self.allocator.free(residue_num);
        const insertion_code = try insertion_code_list.toOwnedSlice(self.allocator);
        errdefer self.allocator.free(insertion_code);
        const source_row: ?[]const u32 = if (self.record_source_rows)
            try source_row_list.toOwnedSlice(self.allocator)
        else
            null;

        return AtomInput{
            .x = x,
            .y = y,
            .z = z,
            .r = r,
            .residue = residue,
            .atom_name = atom_name,
            .element = element,
            .chain_id = chain_id,
            .chain_id_full = chain_id_full,
            .residue_num = residue_num,
            .insertion_code = insertion_code,
            .source_row = source_row,
            .allocator = self.allocator,
        };
    }

    const AtomRecord = struct {
        x: f64,
        y: f64,
        z: f64,
        radius: f64,
        element: elem.Element,
        atom_name: []const u8,
        residue: []const u8,
        chain_id: []const u8,
        residue_num: i32,
        /// Residue number that tells altLoc sites apart. Unlike `residue_num`
        /// it does not depend on the chain ID choice (see `atomRecordFromRow`).
        site_seq: i32,
        /// True when `site_seq` is not a label_seq_id.
        site_seq_is_auth: bool,
        insertion_code: []const u8,
        alt_loc: u8,
        occupancy: f64,
        model_num: ?u32,
        is_hydrogen: bool,
        /// Index of the `_atom_site` row this atom was read from
        source_row: u32 = 0,

        /// label_seq_id and auth_seq_id are separate numberings: with auth
        /// chain IDs a polymer residue and a non-polymer residue can share a
        /// chain and a number, and they are still different residue positions.
        pub fn altLocSite(self: AtomRecord) altloc.Site {
            return .{
                .model_num = self.model_num,
                .chain_id = self.chain_id,
                .seq = self.site_seq,
                .seq_is_auth = self.site_seq_is_auth,
                .insertion_code = self.insertion_code,
                .residue = self.residue,
                .atom_name = self.atom_name,
                .alt_loc = self.alt_loc,
                .occupancy = self.occupancy,
            };
        }
    };

    fn atomRecordFromRow(self: *MmcifParser, row_values: []const []const u8, columns: AtomSiteColumns) !AtomRecord {
        const x = try parseFloat(row_values[columns.cartn_x.?]);
        const y = try parseFloat(row_values[columns.cartn_y.?]);
        const z = try parseFloat(row_values[columns.cartn_z.?]);

        var element_enum = elem.Element.X;
        if (columns.type_symbol) |type_col| {
            const symbol = row_values[type_col];
            if (!cif.isNull(symbol)) {
                element_enum = elem.fromSymbol(symbol);
            }
        }

        const residue = if (columns.getResNameCol()) |res_col| blk: {
            const res = row_values[res_col];
            break :blk if (cif.isNull(res)) "UNK" else res;
        } else "UNK";

        const atom_name = if (columns.getAtomNameCol()) |atom_col| blk: {
            const name = row_values[atom_col];
            break :blk if (cif.isNull(name)) "X" else name;
        } else "X";

        const chain_id = if (columns.getChainCol(self.use_auth_chain)) |chain_col| blk: {
            const chain = row_values[chain_col];
            break :blk if (cif.isNull(chain)) "" else chain;
        } else "";

        // label_seq_id is null ('.' or '?') on every non-polymer row (waters,
        // ligands, glycans); auth_seq_id, together with pdbx_PDB_ins_code,
        // identifies those residues. Rows that have a label_seq_id keep it,
        // and a row with neither value gets 0.
        const label_seq = parseSeqId(row_values, columns.label_seq_id);
        const site_seq = label_seq orelse parseSeqId(row_values, columns.auth_seq_id) orelse 0;
        // With auth chain IDs every row is numbered by auth_seq_id, the number
        // that identifies a residue within an auth chain. Keeping label_seq_id
        // for polymer rows there could give a polymer residue and a water the
        // same chain and number. A row without a usable auth_seq_id falls back
        // to `site_seq`.
        const residue_num = if (self.use_auth_chain)
            parseSeqId(row_values, columns.auth_seq_id) orelse site_seq
        else
            site_seq;

        const insertion_code = if (columns.getInsCodeCol()) |ins_col| blk: {
            const ins_code = row_values[ins_col];
            break :blk if (cif.isNull(ins_code)) "" else ins_code;
        } else "";

        const alt_loc: u8 = if (columns.label_alt_id) |alt_col| blk: {
            const alt_id = row_values[alt_col];
            break :blk if (cif.isNull(alt_id) or alt_id.len == 0) ' ' else alt_id[0];
        } else ' ';

        const occupancy = if (columns.occupancy) |occ_col| blk: {
            const occ = row_values[occ_col];
            break :blk if (cif.isNull(occ)) 0.0 else parsePlainDecimal(occ) orelse std.fmt.parseFloat(f64, occ) catch 0.0;
        } else 0.0;
        const model_num = if (columns.pdbx_pdb_model_num) |model_col| blk: {
            const model = row_values[model_col];
            break :blk if (cif.isNull(model)) null else parsePlainInt(u32, model) orelse std.fmt.parseInt(u32, model, 10) catch null;
        } else null;

        return .{
            .x = x,
            .y = y,
            .z = z,
            .radius = element_enum.vdwRadius(),
            .element = element_enum,
            .atom_name = atom_name,
            .residue = residue,
            .chain_id = chain_id,
            .residue_num = residue_num,
            .site_seq = site_seq,
            .site_seq_is_auth = label_seq == null,
            .insertion_code = insertion_code,
            .alt_loc = alt_loc,
            .occupancy = occupancy,
            .model_num = model_num,
            .is_hydrogen = self.hydrogen_flags != null and isHydrogenRow(row_values, columns),
        };
    }

    /// Hydrogen test shared by `skip_hydrogens` and `hydrogen_flags`
    /// (deuterium D is an isotope of H).
    fn isHydrogenRow(row_values: []const []const u8, columns: AtomSiteColumns) bool {
        const col = columns.type_symbol orelse return false;
        const symbol = row_values[col];
        if (cif.isNull(symbol)) return false;
        // Case-insensitive, and a charge or isotope suffix ("H1+", "D2") does not matter
        const bare = std.mem.trimEnd(u8, symbol, "+-0123456789");
        return bare.len == 1 and (bare[0] == 'H' or bare[0] == 'h' or bare[0] == 'D' or bare[0] == 'd');
    }

    /// Remember the model of the first atom_site row in `first_model` and
    /// report whether this row belongs to it.
    fn isFirstModelRow(row_values: []const []const u8, columns: AtomSiteColumns, first_model: *?[]const u8) bool {
        const col = columns.pdbx_pdb_model_num orelse return true;
        const model = row_values[col];
        if (first_model.*) |first| {
            // Model numbers are short, and nearly every row is of the first model
            if (model.len == 1 and first.len == 1) return model[0] == first[0];
            return std.mem.eql(u8, model, first);
        }
        first_model.* = model;
        return true;
    }

    /// One flag per record, true for the records that survive altLoc
    /// resolution, or null when all of them do. The caller frees the flags.
    fn resolveAltLocs(self: *MmcifParser, atoms: []const AtomRecord) !?[]bool {
        if (!self.first_alt_loc_only) return null;
        return altloc.resolve(AtomRecord, self.allocator, atoms, .{
            .mode = self.alt_loc_mode,
            .id = self.alt_loc_id,
        });
    }

    /// Check if an atom should be included based on filters
    fn shouldIncludeAtom(
        self: *MmcifParser,
        row_values: []const []const u8,
        columns: AtomSiteColumns,
    ) !bool {
        // Check group_PDB filter (ATOM vs HETATM)
        if (self.atom_only) {
            if (columns.group_pdb) |col| {
                const group = row_values[col];
                if (!(group.len == 4 and std.mem.readInt(u32, group[0..4], .little) == comptime std.mem.readInt(u32, "ATOM", .little))) {
                    return false;
                }
            }
        }

        // Check hydrogen filter
        if (self.skip_hydrogens and isHydrogenRow(row_values, columns)) {
            return false;
        }

        // Check model number filter
        if (self.model_num) |target_model| {
            if (columns.pdbx_pdb_model_num) |col| {
                const model_str = row_values[col];
                if (!cif.isNull(model_str)) {
                    const model = parsePlainInt(u32, model_str) orelse std.fmt.parseInt(u32, model_str, 10) catch 1;
                    if (model != target_model) {
                        return false;
                    }
                }
            }
        }

        // Check chain filter
        if (self.chain_filter) |chains| {
            if (columns.getChainCol(self.use_auth_chain)) |col| {
                const chain = row_values[col];
                if (cif.isNull(chain)) {
                    return false;
                }
                // Check if chain is in the filter list
                var found = false;
                for (chains) |target_chain| {
                    if (std.mem.eql(u8, chain, target_chain)) {
                        found = true;
                        break;
                    }
                }
                if (!found) {
                    return false;
                }
            }
        }

        return true;
    }
};

fn hasInlineCcdAtomTag(source: []const u8) bool {
    return std.mem.indexOf(u8, source, "_chem_comp_atom.") != null;
}

fn freeStringItems(allocator: Allocator, items: []const []const u8) void {
    for (items) |item| allocator.free(item);
}

fn estimateAtomSiteRows(remaining_bytes: usize, num_cols: usize) usize {
    if (remaining_bytes == 0) return 16;
    const bytes_per_col = 4;
    const min_row_bytes = @max(num_cols * bytes_per_col, 96);
    return @max(@as(usize, 16), @min(remaining_bytes / min_row_bytes, 128 * 1024));
}

/// Parse a float from a string, handling CIF null values
inline fn parseFloat(s: []const u8) !f64 {
    if (parsePlainDecimal(s)) |value| return value;
    return parseFloatSlow(s);
}

fn parseFloatSlow(s: []const u8) !f64 {
    if (cif.isNull(s)) {
        return ParseError.InvalidCoordinate;
    }

    // Handle parenthetical uncertainty notation: "1.234(5)" -> "1.234"
    var end = s.len;
    for (s, 0..) |c, i| {
        if (c == '(') {
            end = i;
            break;
        }
    }

    return std.fmt.parseFloat(f64, s[0..end]) catch {
        return ParseError.InvalidCoordinate;
    };
}

/// The value of `std.fmt.parseFloat` for a plain decimal (`-12.345`), without
/// its general machinery; null for anything else. Up to 15 digits are an
/// integer that a double holds exactly, and so is the power of ten it is
/// divided by, so the one division rounds correctly.
fn parsePlainDecimal(s: []const u8) ?f64 {
    const powers = [_]f64{ 1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15 };
    const negative = s.len > 0 and s[0] == '-';
    var digits: u64 = 0;
    var n_digits: usize = 0;
    var n_fraction: usize = 0;
    var seen_point = false;
    for (s[@intFromBool(negative)..]) |c| {
        if (c >= '0' and c <= '9') {
            digits = digits * 10 + (c - '0');
            n_digits += 1;
            n_fraction += @intFromBool(seen_point);
            if (n_digits > 15) return null;
        } else if (c == '.' and !seen_point) {
            seen_point = true;
        } else return null;
    }
    if (n_digits == 0) return null;
    const magnitude = @as(f64, @floatFromInt(digits)) / powers[n_fraction];
    return if (negative) -magnitude else magnitude;
}

test "parsePlainDecimal agrees with std.fmt.parseFloat" {
    for ([_][]const u8{ "1.00", "-21.198", "0.50", "-0.0", "0", "-0", "1", ".5", "5.", "-.5", "0.12345678901234", "123456789012345", "-17.062", "100.000" }) |text| {
        const expected = try std.fmt.parseFloat(f64, text);
        const actual = parsePlainDecimal(text).?;
        try std.testing.expectEqual(@as(u64, @bitCast(expected)), @as(u64, @bitCast(actual)));
    }
    for ([_][]const u8{ "", "-", ".", "-.", "+1.5", "1e-1", "0.1234567890123456", "inf", "nan", "1.2.3", "--1", "1-", " 1" }) |text| {
        try std.testing.expectEqual(@as(?f64, null), parsePlainDecimal(text));
    }
    var prng = std.Random.DefaultPrng.init(7);
    var buffer: [24]u8 = undefined;
    for (0..50000) |_| {
        const whole = prng.random().uintLessThan(u32, 100000);
        const fraction = prng.random().uintLessThan(u32, 1000);
        const sign = if (prng.random().boolean()) "-" else "";
        const text = try std.fmt.bufPrint(&buffer, "{s}{d}.{d:0>3}", .{ sign, whole, fraction });
        const expected = try std.fmt.parseFloat(f64, text);
        try std.testing.expectEqual(@as(u64, @bitCast(expected)), @as(u64, @bitCast(parsePlainDecimal(text).?)));
    }
}

/// Parse a seq ID column value. Returns null when the column is absent or the
/// value is CIF null ('.' or '?') or not an integer.
fn parseSeqId(row_values: []const []const u8, col: ?usize) ?i32 {
    const seq_str = row_values[col orelse return null];
    if (cif.isNull(seq_str)) return null;
    return parsePlainInt(i32, seq_str) orelse std.fmt.parseInt(i32, seq_str, 10) catch null;
}

/// The value of `std.fmt.parseInt` in base 10 for an optional minus sign and
/// one to nine digits; null for anything else, which is left to it.
fn parsePlainInt(comptime Int: type, s: []const u8) ?Int {
    const negative = s.len > 0 and s[0] == '-';
    if (negative and @typeInfo(Int).int.signedness == .unsigned) return null;
    const digits = s[@intFromBool(negative)..];
    if (digits.len == 0 or digits.len > 9) return null;
    var magnitude: u32 = 0;
    for (digits) |c| {
        if (c < '0' or c > '9') return null;
        magnitude = magnitude * 10 + (c - '0');
    }
    // At most 999,999,999, which fits both i32 and u32
    const value: i64 = if (negative) -@as(i64, magnitude) else magnitude;
    return @intCast(value);
}

test "parsePlainInt agrees with std.fmt.parseInt" {
    for ([_][]const u8{ "0", "1", "-1", "-0", "42", "999999999", "-999999999", "007", "1234" }) |text| {
        try std.testing.expectEqual(try std.fmt.parseInt(i32, text, 10), parsePlainInt(i32, text).?);
    }
    for ([_][]const u8{ "0", "1", "42", "999999999", "007" }) |text| {
        try std.testing.expectEqual(try std.fmt.parseInt(u32, text, 10), parsePlainInt(u32, text).?);
    }
    for ([_][]const u8{ "", "-", "+1", "1_000", "1234567890", "12a", " 1", "1 ", "0x10", "--1" }) |text| {
        try std.testing.expectEqual(@as(?i32, null), parsePlainInt(i32, text));
    }
    try std.testing.expectEqual(@as(?u32, null), parsePlainInt(u32, "-1"));
    try std.testing.expectEqual(@as(?u32, null), parsePlainInt(u32, "-0"));
}

/// Case-insensitive string comparison
fn eqlIgnoreCase(a: []const u8, b: []const u8) bool {
    if (a.len != b.len) return false;
    for (a, b) |ca, cb| {
        if (std.ascii.toLower(ca) != std.ascii.toLower(cb)) {
            return false;
        }
    }
    return true;
}

/// Case-insensitive prefix check
fn startsWithIgnoreCase(haystack: []const u8, prefix: []const u8) bool {
    if (haystack.len < prefix.len) return false;
    for (haystack[0..prefix.len], prefix) |h, p| {
        if (std.ascii.toLower(h) != std.ascii.toLower(p)) {
            return false;
        }
    }
    return true;
}

// ============================================================================
// Tests
// ============================================================================

/// Shared `_atom_site` header (with its `loop_` line) for tests; columns: id, element, atom, residue, xyz.
const test_header_atom_comp =
    \\loop_
    \\_atom_site.id
    \\_atom_site.type_symbol
    \\_atom_site.label_atom_id
    \\_atom_site.label_comp_id
    \\_atom_site.Cartn_x
    \\_atom_site.Cartn_y
    \\_atom_site.Cartn_z
    \\
;

/// Shared `_atom_site` header (with its `loop_` line) for tests; columns: id, element, atom, residue, chain, xyz.
const test_header_asym =
    \\loop_
    \\_atom_site.id
    \\_atom_site.type_symbol
    \\_atom_site.label_atom_id
    \\_atom_site.label_comp_id
    \\_atom_site.label_asym_id
    \\_atom_site.Cartn_x
    \\_atom_site.Cartn_y
    \\_atom_site.Cartn_z
    \\
;

/// Shared `_atom_site` header (with its `loop_` line) for tests; columns: id, element, xyz.
const test_header_id_xyz =
    \\loop_
    \\_atom_site.id
    \\_atom_site.type_symbol
    \\_atom_site.Cartn_x
    \\_atom_site.Cartn_y
    \\_atom_site.Cartn_z
    \\
;

/// Shared `_atom_site` header (with its `loop_` line) for tests; columns: id, element, atom, residue, group_PDB, xyz.
const test_header_comp_group =
    \\loop_
    \\_atom_site.id
    \\_atom_site.type_symbol
    \\_atom_site.label_atom_id
    \\_atom_site.label_comp_id
    \\_atom_site.group_PDB
    \\_atom_site.Cartn_x
    \\_atom_site.Cartn_y
    \\_atom_site.Cartn_z
    \\
;

/// Shared `_atom_site` header (with its `loop_` line) for tests; columns: id, element, atom, residue, chain, label_seq_id, model number, xyz.
const test_header_model_num =
    \\loop_
    \\_atom_site.id
    \\_atom_site.type_symbol
    \\_atom_site.label_atom_id
    \\_atom_site.label_comp_id
    \\_atom_site.label_asym_id
    \\_atom_site.label_seq_id
    \\_atom_site.pdbx_PDB_model_num
    \\_atom_site.Cartn_x
    \\_atom_site.Cartn_y
    \\_atom_site.Cartn_z
    \\
;

/// Shared `_atom_site` header (with its `loop_` line) for tests; columns: id, element, atom, residue, chain, label_seq_id, altloc, occupancy, xyz.
const test_header_altloc_occupancy =
    \\loop_
    \\_atom_site.id
    \\_atom_site.type_symbol
    \\_atom_site.label_atom_id
    \\_atom_site.label_comp_id
    \\_atom_site.label_asym_id
    \\_atom_site.label_seq_id
    \\_atom_site.label_alt_id
    \\_atom_site.occupancy
    \\_atom_site.Cartn_x
    \\_atom_site.Cartn_y
    \\_atom_site.Cartn_z
    \\
;

/// Shared `_atom_site` header (with its `loop_` line) for tests; columns: group_PDB, element, atom, residue, chain, label_seq_id, xyz, auth_seq_id, auth_asym_id.
const test_header_auth_chain =
    \\loop_
    \\_atom_site.group_PDB
    \\_atom_site.type_symbol
    \\_atom_site.label_atom_id
    \\_atom_site.label_comp_id
    \\_atom_site.label_asym_id
    \\_atom_site.label_seq_id
    \\_atom_site.Cartn_x
    \\_atom_site.Cartn_y
    \\_atom_site.Cartn_z
    \\_atom_site.auth_seq_id
    \\_atom_site.auth_asym_id
    \\
;

test "parse simple mmCIF" {
    const source =
        \\data_TEST
        \\#
        \\
    ++ test_header_atom_comp ++
        \\1 C CA ALA 10.000 20.000 30.000
        \\2 N N  ALA 11.000 21.000 31.000
        \\3 O O  ALA 12.000 22.000 32.000
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 3), input.atomCount());

    // Check coordinates
    try std.testing.expectApproxEqAbs(@as(f64, 10.0), input.x[0], 0.001);
    try std.testing.expectApproxEqAbs(@as(f64, 20.0), input.y[0], 0.001);
    try std.testing.expectApproxEqAbs(@as(f64, 30.0), input.z[0], 0.001);

    try std.testing.expectApproxEqAbs(@as(f64, 11.0), input.x[1], 0.001);
    try std.testing.expectApproxEqAbs(@as(f64, 21.0), input.y[1], 0.001);
    try std.testing.expectApproxEqAbs(@as(f64, 31.0), input.z[1], 0.001);

    // Check residue names
    try std.testing.expectEqualStrings("ALA", input.residue.?[0].slice());
    try std.testing.expectEqualStrings("ALA", input.residue.?[1].slice());

    // Check atom names
    try std.testing.expectEqualStrings("CA", input.atom_name.?[0].slice());
    try std.testing.expectEqualStrings("N", input.atom_name.?[1].slice());

    // Check elements
    try std.testing.expectEqual(@as(u8, 6), input.element.?[0]); // C
    try std.testing.expectEqual(@as(u8, 7), input.element.?[1]); // N
    try std.testing.expectEqual(@as(u8, 8), input.element.?[2]); // O
}

test "parse mmCIF keeps extended chain IDs when label_asym_id exceeds four characters" {
    const source =
        \\data_TEST
        \\
    ++ test_header_asym ++
        \\1 C CA ALA ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefg 10.000 20.000 30.000
        \\2 N N  ALA ABCDEFGHIJKLMNOPQRSTUVWXYZabcdef  11.000 21.000 31.000
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 2), input.atomCount());
    try std.testing.expect(input.chain_id_full != null);
    try std.testing.expectEqualStrings("ABCD", input.chain_id.?[0].slice());
    try std.testing.expectEqualStrings("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefg", input.chain_id_full.?[0]);
    try std.testing.expectEqualStrings("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdef", input.chain_id_full.?[1]);
}

test "parse mmCIF backfills extended chain IDs after short chains" {
    const source =
        \\data_TEST
        \\
    ++ test_header_asym ++
        \\1 C CA ALA A         10.000 20.000 30.000
        \\2 N N  GLY LONGCHAIN 11.000 21.000 31.000
        \\3 O O  SER B         12.000 22.000 32.000
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 3), input.atomCount());
    try std.testing.expect(input.chain_id_full != null);
    try std.testing.expectEqual(input.atomCount(), input.chain_id_full.?.len);
    try std.testing.expectEqualStrings("A", input.chain_id_full.?[0]);
    try std.testing.expectEqualStrings("LONGCHAIN", input.chain_id_full.?[1]);
    try std.testing.expectEqualStrings("B", input.chain_id_full.?[2]);
    try std.testing.expectEqualStrings("LONG", input.chain_id.?[1].slice());
}

test "parse with alternate locations" {
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_alt_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\1 C CA ALA . 10.0 20.0 30.0
        \\2 C CB ALA A 11.0 21.0 31.0
        \\3 C CB ALA B 11.5 21.5 31.5
        \\4 N N  ALA . 12.0 22.0 32.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    parser.first_alt_loc_only = true;
    var input = try parser.parse(source);
    defer input.deinit();

    // Should have 3 atoms (CB with alt B should be excluded)
    try std.testing.expectEqual(@as(usize, 3), input.atomCount());

    try std.testing.expectEqualStrings("CA", input.atom_name.?[0].slice());
    try std.testing.expectEqualStrings("CB", input.atom_name.?[1].slice()); // alt A
    try std.testing.expectEqualStrings("N", input.atom_name.?[2].slice());
}

test "parse with parenthetical uncertainty" {
    const source =
        \\data_TEST
        \\
    ++ test_header_id_xyz ++
        \\1 C 10.123(45) 20.456(67) 30.789(89)
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 1), input.atomCount());
    try std.testing.expectApproxEqAbs(@as(f64, 10.123), input.x[0], 0.001);
    try std.testing.expectApproxEqAbs(@as(f64, 20.456), input.y[0], 0.001);
    try std.testing.expectApproxEqAbs(@as(f64, 30.789), input.z[0], 0.001);
}

test "case insensitive field names" {
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.ID
        \\_atom_site.TYPE_SYMBOL
        \\_atom_site.CARTN_X
        \\_atom_site.CARTN_Y
        \\_atom_site.CARTN_Z
        \\1 C 10.0 20.0 30.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 1), input.atomCount());
    try std.testing.expectApproxEqAbs(@as(f64, 10.0), input.x[0], 0.001);
}

test "a truncated atom_site loop is an error" {
    const header =
        \\data_TEST
        \\
    ++ test_header_id_xyz ++
        \\1 C 10.0 20.0 30.0
        \\
    ;
    var parser = MmcifParser.init(std.testing.allocator);

    // Short final row
    try std.testing.expectError(ParseError.TruncatedAtomSite, parser.parse(header ++ "2 N 11.0 21.0\n"));
    // Unterminated quote and text block
    try std.testing.expectError(ParseError.MalformedAtomSite, parser.parse(header ++ "2 'N 11.0 21.0 31.0\n"));
    try std.testing.expectError(ParseError.MalformedAtomSite, parser.parse(header ++ "2 N 11.0 21.0\n;31.0\n"));

    // A complete file still parses
    var input = try parser.parse(header ++ "2 N 11.0 21.0 31.0\n#\n");
    defer input.deinit();
    try std.testing.expectEqual(@as(usize, 2), input.atomCount());
}

test "a single atom written without loop_ is accepted" {
    const source =
        \\data_TEST
        \\_entry.id TEST
        \\_atom_site.group_PDB ATOM
        \\_atom_site.id 1
        \\_atom_site.type_symbol C
        \\_atom_site.label_atom_id CA
        \\_atom_site.label_comp_id ALA
        \\_atom_site.Cartn_x 10.5
        \\_atom_site.Cartn_y 20.5
        \\_atom_site.Cartn_z 30.5
        \\#
        \\loop_
        \\_other.a
        \\_other.b
        \\1 2
    ;
    var parser = MmcifParser.init(std.testing.allocator);
    var input = try parser.parse(source);
    defer input.deinit();
    try std.testing.expectEqual(@as(usize, 1), input.atomCount());
    try std.testing.expectApproxEqAbs(@as(f64, 10.5), input.x[0], 1e-9);
    try std.testing.expectApproxEqAbs(@as(f64, 30.5), input.z[0], 1e-9);
    try std.testing.expectEqualStrings("ALA", input.residue.?[0].slice());
}

test "hydrogen filter ignores case and charges" {
    const source =
        \\data_TEST
        \\
    ++ test_header_id_xyz ++
        \\1 C 1.0 2.0 3.0
        \\2 h 4.0 5.0 6.0
        \\3 H1+ 7.0 8.0 9.0
        \\4 D 1.0 1.0 1.0
        \\5 d 2.0 2.0 2.0
        \\6 He 3.0 3.0 3.0
        \\7 Dy 4.0 4.0 4.0
        \\#
    ;
    var parser = MmcifParser.init(std.testing.allocator);
    var input = try parser.parse(source);
    defer input.deinit();
    try std.testing.expectEqual(@as(usize, 3), input.atomCount());
}

test "missing required fields" {
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\1 C 10.0 20.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    const result = parser.parse(source);
    try std.testing.expectError(ParseError.MissingCoordinateField, result);
}

test "no atom_site loop" {
    const source =
        \\data_TEST
        \\loop_
        \\_cell.length_a
        \\_cell.length_b
        \\10.0 20.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    const result = parser.parse(source);
    try std.testing.expectError(ParseError.NoAtomSiteLoop, result);
}

test "parse with HETATM filter (default atom_only=true)" {
    const source =
        \\data_TEST
        \\
    ++ test_header_comp_group ++
        \\1 N N   ALA ATOM   10.0 20.0 30.0
        \\2 C CA  ALA ATOM   11.0 21.0 31.0
        \\3 O O   HOH HETATM 12.0 22.0 32.0
        \\#
    ;

    // Default: atom_only=true -> HETATM excluded
    var parser = MmcifParser.init(std.testing.allocator);
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 2), input.atomCount());

    // Include HETATM
    var parser2 = MmcifParser.init(std.testing.allocator);
    parser2.atom_only = false;
    var input2 = try parser2.parse(source);
    defer input2.deinit();

    try std.testing.expectEqual(@as(usize, 3), input2.atomCount());
}

test "parse mmCIF default model selection includes all models" {
    const source =
        \\data_TEST
        \\
    ++ test_header_model_num ++
        \\1 C CA ALA A 1 1 10.0 20.0 30.0
        \\2 C CA GLY B 2 2 11.0 21.0 31.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 2), input.atomCount());
    try std.testing.expectEqualStrings("A", input.chain_id.?[0].slice());
    try std.testing.expectEqualStrings("B", input.chain_id.?[1].slice());
}

test "parse mmCIF explicit model selection filters requested model" {
    const source =
        \\data_TEST
        \\
    ++ test_header_model_num ++
        \\1 C CA ALA A 1 1 10.0 20.0 30.0
        \\2 C CA GLY B 2 2 11.0 21.0 31.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    parser.model_num = 2;
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 1), input.atomCount());
    try std.testing.expectEqualStrings("B", input.chain_id.?[0].slice());
}

test "parse mmCIF first_model_only keeps the first model whatever its number" {
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_asym_id
        \\_atom_site.label_seq_id
        \\_atom_site.pdbx_PDB_model_num
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\ATOM   1 C CA ALA A 1 7 10.0 20.0 30.0
        \\HETATM 2 O O  HOH B . 7 12.0 20.0 30.0
        \\ATOM   3 C CA ALA A 1 8 11.0 21.0 31.0
        \\HETATM 4 O O  HOH B . 8 13.0 21.0 31.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    parser.atom_only = false;
    parser.first_model_only = true;
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 2), input.atomCount());
    try std.testing.expectEqual(@as(f64, 10.0), input.x[0]);
    try std.testing.expectEqual(@as(f64, 12.0), input.x[1]);
}

test "parse mmCIF hydrogen_flags marks the atoms skip_hydrogens would drop" {
    const allocator = std.testing.allocator;
    const source =
        \\data_TEST
        \\
    ++ test_header_atom_comp ++
        \\1 N N  ALA 10.0 20.0 30.0
        \\2 H H  ALA 10.5 20.5 30.5
        \\3 D D  ALA 11.0 21.0 31.0
        \\4 C CA ALA 12.0 22.0 32.0
        \\#
    ;

    var flags: std.ArrayListUnmanaged(bool) = .empty;
    defer flags.deinit(allocator);

    var parser = MmcifParser.init(allocator);
    parser.skip_hydrogens = false;
    parser.hydrogen_flags = &flags;
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 4), input.atomCount());
    try std.testing.expectEqualSlices(bool, &.{ false, true, true, false }, flags.items);

    // The flags describe the returned atoms, so a second parse replaces them.
    parser.skip_hydrogens = true;
    var heavy = try parser.parse(source);
    defer heavy.deinit();
    try std.testing.expectEqual(@as(usize, 2), heavy.atomCount());
    try std.testing.expectEqualSlices(bool, &.{ false, false }, flags.items);
}

test "parse mmCIF handles quoted atom_site values" {
    const source =
        \\data_TEST
        \\
    ++ test_header_asym ++
        \\1 C "C A" "M ET" "A#1" 10.0 20.0 30.0
        \\2 N 'N''X' GLY B 11.0 21.0 31.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 2), input.atomCount());
    try std.testing.expectEqualStrings("C A", input.atom_name.?[0].slice());
    try std.testing.expectEqualStrings("M ET", input.residue.?[0].slice());
    try std.testing.expectEqualStrings("A#1", input.chain_id.?[0].slice());
    try std.testing.expectEqualStrings("N''X", input.atom_name.?[1].slice());
}

test "parse mmCIF skips semicolon text in ignored atom_site column" {
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\_atom_site.pdbx_description
        \\1 C CA ALA 10.0 20.0 30.0
        \\;
        \\ignored atom-site text
        \\still ignored
        \\;
        \\2 N N GLY 11.0 21.0 31.0 plain
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 2), input.atomCount());
    try std.testing.expectApproxEqAbs(@as(f64, 10.0), input.x[0], 0.001);
    try std.testing.expectApproxEqAbs(@as(f64, 11.0), input.x[1], 0.001);
}

test "parse mmCIF atom_site stops at new data block" {
    const source =
        \\data_ONE
        \\
    ++ test_header_id_xyz ++
        \\1 C 10.0 20.0 30.0
        \\data_TWO
        \\
    ++ test_header_id_xyz ++
        \\2 N 11.0 21.0 31.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 1), input.atomCount());
    try std.testing.expectApproxEqAbs(@as(f64, 10.0), input.x[0], 0.001);
}

test "parse mmCIF null coordinate is invalid" {
    const source =
        \\data_TEST
        \\
    ++ test_header_id_xyz ++
        \\1 C . 20.0 30.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    const result = parser.parse(source);
    try std.testing.expectError(ParseError.InvalidCoordinate, result);
}

test "parse mmCIF model filter keeps null model values" {
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\_atom_site.label_asym_id
        \\_atom_site.pdbx_PDB_model_num
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\1 C A ? 10.0 20.0 30.0
        \\2 C B 2 11.0 21.0 31.0
        \\3 C C 3 12.0 22.0 32.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    parser.model_num = 2;
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 2), input.atomCount());
    try std.testing.expectEqualStrings("A", input.chain_id.?[0].slice());
    try std.testing.expectEqualStrings("B", input.chain_id.?[1].slice());
}

test "parse mmCIF auth chain filter uses auth_asym_id" {
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\_atom_site.label_asym_id
        \\_atom_site.auth_asym_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\1 C L1 A 10.0 20.0 30.0
        \\2 C L2 B 11.0 21.0 31.0
        \\#
    ;
    const chains = [_][]const u8{"A"};

    var parser = MmcifParser.init(std.testing.allocator);
    parser.use_auth_chain = true;
    parser.chain_filter = chains[0..];
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 1), input.atomCount());
    try std.testing.expectEqualStrings("A", input.chain_id.?[0].slice());
}

test "parse mmCIF altLoc selection keeps highest occupancy without A" {
    const source =
        \\data_TEST
        \\
    ++ test_header_altloc_occupancy ++
        \\1 C CB ALA A 1 B 0.40 10.0 20.0 30.0
        \\2 C CB ALA A 1 C 0.70 11.0 21.0 31.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 1), input.atomCount());
    try std.testing.expectApproxEqAbs(@as(f64, 11.0), input.x[0], 0.001);
}

test "parse mmCIF null altLoc is treated as blank" {
    const source =
        \\data_TEST
        \\
    ++ test_header_altloc_occupancy ++
        \\1 C CB ALA A 1 ? 1.00 10.0 20.0 30.0
        \\2 C CB ALA A 1 B 0.50 11.0 21.0 31.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 1), input.atomCount());
    try std.testing.expectApproxEqAbs(@as(f64, 10.0), input.x[0], 0.001);
}

test "parse mmCIF altLoc all mode keeps every alternate" {
    const source =
        \\data_TEST
        \\
    ++ test_header_altloc_occupancy ++
        \\1 C CB ALA A 1 A 0.60 10.0 20.0 30.0
        \\2 C CB ALA A 1 B 0.40 11.0 21.0 31.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    parser.alt_loc_mode = .all;
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 2), input.atomCount());
    try std.testing.expectApproxEqAbs(@as(f64, 10.0), input.x[0], 0.001);
    try std.testing.expectApproxEqAbs(@as(f64, 11.0), input.x[1], 0.001);
}

test "parse mmCIF altLoc none mode rejects non-blank alternate" {
    const source =
        \\data_TEST
        \\
    ++ test_header_altloc_occupancy ++
        \\1 C CB ALA A 1 A 0.60 10.0 20.0 30.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    parser.alt_loc_mode = .none;
    const result = parser.parse(source);
    try std.testing.expectError(ParseError.UnexpectedAltLoc, result);
}

test "parse mmCIF altLoc none mode accepts blank alternates" {
    const source =
        \\data_TEST
        \\
    ++ test_header_altloc_occupancy ++
        \\1 C CB ALA A 1 . 1.00 10.0 20.0 30.0
        \\2 C CG ALA A 1 ? 1.00 11.0 21.0 31.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    parser.alt_loc_mode = .none;
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 2), input.atomCount());
}

test "parse mmCIF altLoc selected ID keeps blank and requested alternate" {
    const source =
        \\data_TEST
        \\
    ++ test_header_altloc_occupancy ++
        \\1 C CA ALA A 1 . 1.00 9.0 19.0 29.0
        \\2 C CB ALA A 1 A 0.60 10.0 20.0 30.0
        \\3 C CB ALA A 1 B 0.40 11.0 21.0 31.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    parser.alt_loc_mode = .selected;
    parser.alt_loc_id = 'B';
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 2), input.atomCount());
    try std.testing.expectApproxEqAbs(@as(f64, 9.0), input.x[0], 0.001);
    try std.testing.expectApproxEqAbs(@as(f64, 11.0), input.x[1], 0.001);
}

test "parse mmCIF altLoc highest occupancy mode ignores A preference" {
    const source =
        \\data_TEST
        \\
    ++ test_header_altloc_occupancy ++
        \\1 C CB ALA A 1 A 0.40 10.0 20.0 30.0
        \\2 C CB ALA A 1 B 0.70 11.0 21.0 31.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    parser.alt_loc_mode = .highest_occupancy;
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 1), input.atomCount());
    try std.testing.expectApproxEqAbs(@as(f64, 11.0), input.x[0], 0.001);
}

test "parse mmCIF altLoc highest occupancy mode keeps the first alternate of a tie" {
    // CA of residue 1 is a 0.50/0.50 pair, CB a three-way tie, and CA of
    // residue 2 a tie whose first alternate is B.
    const source =
        \\data_TEST
        \\
    ++ test_header_altloc_occupancy ++
        \\1 N N  ALA A 1 . 1.00 1.0 0.0 0.0
        \\2 C CA ALA A 1 A 0.50 2.0 0.0 0.0
        \\3 C CA ALA A 1 B 0.50 3.0 0.0 0.0
        \\4 C CB ALA A 1 A 0.33 4.0 0.0 0.0
        \\5 C CB ALA A 1 B 0.33 5.0 0.0 0.0
        \\6 C CB ALA A 1 C 0.33 6.0 0.0 0.0
        \\7 C C  ALA A 1 . 1.00 7.0 0.0 0.0
        \\8 C CA GLY A 2 B 0.50 8.0 0.0 0.0
        \\9 C CA GLY A 2 A 0.50 9.0 0.0 0.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    parser.alt_loc_mode = .highest_occupancy;
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqualSlices(f64, &.{ 1.0, 2.0, 4.0, 7.0, 8.0 }, input.x);

    // `auto` prefers A wherever it comes in the file
    parser.alt_loc_mode = .auto;
    var auto_input = try parser.parse(source);
    defer auto_input.deinit();

    try std.testing.expectEqualSlices(f64, &.{ 1.0, 2.0, 4.0, 7.0, 9.0 }, auto_input.x);
}

test "parse mmCIF altLoc highest occupancy mode keeps one alternate without an occupancy column" {
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_asym_id
        \\_atom_site.label_seq_id
        \\_atom_site.label_alt_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\1 N N  ALA A 1 . 1.0 0.0 0.0
        \\2 C CA ALA A 1 B 2.0 0.0 0.0
        \\3 C CA ALA A 1 A 3.0 0.0 0.0
        \\4 C C  ALA A 1 . 4.0 0.0 0.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    parser.alt_loc_mode = .highest_occupancy;
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqualSlices(f64, &.{ 1.0, 2.0, 4.0 }, input.x);
}

test "parse mmCIF altLoc highest occupancy mode keeps every atom without an altLoc" {
    // Two chains without chain IDs repeat the residue number, so their atoms
    // share a site. They are not alternates of each other.
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_seq_id
        \\_atom_site.label_alt_id
        \\_atom_site.occupancy
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\1 C CA ALA 1 . 1.00 1.0 0.0 0.0
        \\2 C CB ALA 1 A 0.50 2.0 0.0 0.0
        \\3 C CB ALA 1 B 0.50 3.0 0.0 0.0
        \\4 C CA ALA 1 . 0.80 4.0 0.0 0.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    parser.alt_loc_mode = .highest_occupancy;
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqualSlices(f64, &.{ 1.0, 2.0, 4.0 }, input.x);
}

test "parse mmCIF altLoc selection is per atom site and keeps later B-only sites" {
    const source =
        \\data_TEST
        \\
    ++ test_header_altloc_occupancy ++
        \\1 C CA ALA A 1 A 0.60 10.0 20.0 30.0
        \\2 C CA ALA A 1 B 0.40 12.0 22.0 32.0
        \\3 C CA GLY A 2 B 0.50 14.0 24.0 34.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 2), input.atomCount());
    try std.testing.expectApproxEqAbs(@as(f64, 10.0), input.x[0], 0.001);
    try std.testing.expectApproxEqAbs(@as(f64, 14.0), input.x[1], 0.001);
    try std.testing.expectEqual(@as(i32, 2), input.residue_num.?[1]);
}

test "parse mmCIF altLoc selection is scoped by model" {
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_asym_id
        \\_atom_site.label_seq_id
        \\_atom_site.label_alt_id
        \\_atom_site.occupancy
        \\_atom_site.pdbx_PDB_model_num
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\1 C CA ALA A 1 A 0.60 1 10.0 20.0 30.0
        \\2 C CA ALA A 1 B 0.40 1 12.0 22.0 32.0
        \\3 C CA ALA A 1 B 0.50 2 14.0 24.0 34.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 2), input.atomCount());
    try std.testing.expectApproxEqAbs(@as(f64, 10.0), input.x[0], 0.001);
    try std.testing.expectApproxEqAbs(@as(f64, 14.0), input.x[1], 0.001);
}

test "parse mmCIF altLoc keeps one residue where alternates are different residues" {
    // Residue 2 is PRO as altLoc A and SER as altLoc B, with a shared N that
    // has no altLoc. Residue 3 is LEU as A and ILE as B at equal occupancy.
    // The x coordinate is the atom's row number.
    const source =
        \\data_TEST
        \\
    ++ test_header_altloc_occupancy ++
        \\1  N N   GLY A 1 . 1.00 1.0  0.0 0.0
        \\2  C CA  GLY A 1 . 1.00 2.0  0.0 0.0
        \\3  N N   PRO A 2 . 1.00 3.0  0.0 0.0
        \\4  C CA  PRO A 2 A 0.40 4.0  0.0 0.0
        \\5  C CB  PRO A 2 A 0.40 5.0  0.0 0.0
        \\6  C CG  PRO A 2 A 0.40 6.0  0.0 0.0
        \\7  C CD  PRO A 2 A 0.40 7.0  0.0 0.0
        \\8  C CA  SER A 2 B 0.60 8.0  0.0 0.0
        \\9  C CB  SER A 2 B 0.60 9.0  0.0 0.0
        \\10 O OG  SER A 2 B 0.60 10.0 0.0 0.0
        \\11 N N   LEU A 3 A 0.50 11.0 0.0 0.0
        \\12 C CA  LEU A 3 A 0.50 12.0 0.0 0.0
        \\13 C CD1 LEU A 3 A 0.50 13.0 0.0 0.0
        \\14 N N   ILE A 3 B 0.50 14.0 0.0 0.0
        \\15 C CA  ILE A 3 B 0.50 15.0 0.0 0.0
        \\16 C CG2 ILE A 3 B 0.50 16.0 0.0 0.0
        \\17 C CD1 ILE A 3 B 0.50 17.0 0.0 0.0
        \\#
    ;

    const Case = struct {
        mode: AltLocMode,
        id: u8 = 'A',
        x: []const f64,
        /// Residue names at positions 2 (apart from the shared N) and 3
        residues: [2][]const u8,
    };
    const cases = [_]Case{
        // A is preferred
        .{ .mode = .auto, .x = &.{ 1, 2, 3, 4, 5, 6, 7, 11, 12, 13 }, .residues = .{ "PRO", "LEU" } },
        .{ .mode = .selected, .id = 'A', .x = &.{ 1, 2, 3, 4, 5, 6, 7, 11, 12, 13 }, .residues = .{ "PRO", "LEU" } },
        .{ .mode = .selected, .id = 'B', .x = &.{ 1, 2, 3, 8, 9, 10, 14, 15, 16, 17 }, .residues = .{ "SER", "ILE" } },
        // SER has the higher occupancy, and LEU comes first in a tie
        .{ .mode = .highest_occupancy, .x = &.{ 1, 2, 3, 8, 9, 10, 11, 12, 13 }, .residues = .{ "SER", "LEU" } },
    };
    for (cases) |case| {
        var parser = MmcifParser.init(std.testing.allocator);
        parser.alt_loc_mode = case.mode;
        parser.alt_loc_id = case.id;
        var input = try parser.parse(source);
        defer input.deinit();

        try std.testing.expectEqualSlices(f64, case.x, input.x);
        for (input.x, input.residue_num.?, input.residue.?) |x, residue_num, residue| {
            if (residue_num == 1 or x == 3.0) continue;
            try std.testing.expectEqualStrings(case.residues[@intCast(residue_num - 2)], residue.slice());
        }
    }

    // A site without the selected ID loses its alternates, as before
    var parser = MmcifParser.init(std.testing.allocator);
    parser.alt_loc_mode = .selected;
    parser.alt_loc_id = 'C';
    var selected_c = try parser.parse(source);
    defer selected_c.deinit();
    try std.testing.expectEqualSlices(f64, &.{ 1, 2, 3 }, selected_c.x);

    parser.alt_loc_mode = .all;
    var all = try parser.parse(source);
    defer all.deinit();
    try std.testing.expectEqual(@as(usize, 17), all.atomCount());

    parser.alt_loc_mode = .none;
    try std.testing.expectError(ParseError.UnexpectedAltLoc, parser.parse(source));
}

test "parse mmCIF resolves the altLocs of a large file in linear time" {
    const allocator = std.testing.allocator;

    // 30,000 residues whose CA has the alternates A and B
    const n_residues = 30_000;
    var source = std.ArrayListUnmanaged(u8).empty;
    defer source.deinit(allocator);
    try source.appendSlice(allocator,
        \\data_TEST
        \\loop_
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_alt_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_asym_id
        \\_atom_site.label_seq_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\_atom_site.occupancy
        \\
    );
    for (0..n_residues) |i| {
        for ("AB", 0..) |alt_loc, k| {
            var buf: [96]u8 = undefined;
            try source.appendSlice(allocator, try std.fmt.bufPrint(
                &buf,
                "C CA {c} ALA A {d} {d}.0 {d}.0 0.0 0.50\n",
                .{ alt_loc, i + 1, i % 1000, k },
            ));
        }
    }
    try source.appendSlice(allocator, "#\n");

    var parser = MmcifParser.init(allocator);
    const start = std.Io.Timestamp.now(std.testing.io, .awake);
    var input = try parser.parse(source.items);
    defer input.deinit();
    const elapsed_ns = start.untilNow(std.testing.io, .awake).nanoseconds;

    try std.testing.expectEqual(@as(usize, n_residues), input.atomCount());
    for (input.x, input.y, 0..) |x, y, i| {
        try std.testing.expectEqual(@as(f64, @floatFromInt(i % 1000)), x);
        try std.testing.expectEqual(@as(f64, 0.0), y); // alternate A
    }

    // A scan over all atoms for every alternate takes about a minute here
    // in a debug build, and the hash maps a few milliseconds
    try std.testing.expect(elapsed_ns < 15 * std.time.ns_per_s);
}

test "parse mmCIF numbers non-polymer rows by auth_seq_id when label_seq_id is null" {
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_asym_id
        \\_atom_site.label_seq_id
        \\_atom_site.pdbx_PDB_ins_code
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\_atom_site.auth_seq_id
        \\ATOM   N N  GLY A 5 ? 10.0 20.0 30.0 25
        \\ATOM   C CA GLY A 5 ? 11.0 20.0 30.0 25
        \\ATOM   N N  ALA A 6 ? 12.0 20.0 30.0 26
        \\HETATM C C1 NAG B . ? 13.0 20.0 30.0 301
        \\HETATM O O  HOH C . ? 14.0 20.0 30.0 101
        \\HETATM O O  HOH C ? ? 15.0 20.0 30.0 102
        \\HETATM O O  HOH C . A 16.0 20.0 30.0 102
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    parser.atom_only = false;
    var input = try parser.parse(source);
    defer input.deinit();

    // Polymer rows keep label_seq_id (5, 6), not auth_seq_id (25, 26).
    try std.testing.expectEqualSlices(i32, &.{ 5, 5, 6, 301, 101, 102, 102 }, input.residue_num.?);
    try std.testing.expectEqualStrings("", input.insertion_code.?[5].slice());
    try std.testing.expectEqualStrings("A", input.insertion_code.?[6].slice());
}

test "parse mmCIF altLoc selection keeps waters apart when label_seq_id is null" {
    // Water 101 has no altLoc, 102 has A and B, 103 only B, 104 only C. They
    // share a chain and a null label_seq_id, and are four different residues.
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_alt_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_asym_id
        \\_atom_site.label_seq_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\_atom_site.occupancy
        \\_atom_site.auth_seq_id
        \\ATOM   N N  . GLY A 1 1.0 0.0 0.0 1.00 1
        \\ATOM   C CA . GLY A 1 2.0 0.0 0.0 1.00 1
        \\ATOM   C C  . GLY A 1 3.0 0.0 0.0 1.00 1
        \\ATOM   O O  . GLY A 1 4.0 0.0 0.0 1.00 1
        \\HETATM O O  . HOH B . 5.0 0.0 0.0 1.00 101
        \\HETATM O O  A HOH B . 6.0 0.0 0.0 0.60 102
        \\HETATM O O  B HOH B . 7.0 0.0 0.0 0.40 102
        \\HETATM O O  B HOH B . 8.0 0.0 0.0 0.50 103
        \\HETATM O O  C HOH B . 9.0 0.0 0.0 0.50 104
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    parser.atom_only = false;
    var input = try parser.parse(source);
    defer input.deinit();

    // Only the B alternate of water 102 is dropped.
    try std.testing.expectEqualSlices(f64, &.{ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 9.0 }, input.x);
    try std.testing.expectEqualSlices(i32, &.{ 1, 1, 1, 1, 101, 102, 103, 104 }, input.residue_num.?);
}

test "parse mmCIF auth chains report auth_seq_id and separate altLoc sites" {
    // With auth chain IDs every row is numbered by auth_seq_id. The polymer
    // GLY (label_seq_id 2, auth_seq_id 12) and the free GLY ligand
    // (auth_seq_id 2) share chain A and residue name, and the ligand's number
    // equals the polymer's label_seq_id. They are still separate altLoc sites.
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_alt_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_asym_id
        \\_atom_site.label_seq_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\_atom_site.occupancy
        \\_atom_site.auth_seq_id
        \\_atom_site.auth_asym_id
        \\ATOM   C CA . GLY A 2 1.0 0.0 0.0 1.00 12  A
        \\HETATM C CA A GLY B . 2.0 0.0 0.0 0.60 2   A
        \\HETATM C CA B GLY B . 3.0 0.0 0.0 0.40 2   A
        \\HETATM O O  . HOH C . 4.0 0.0 0.0 1.00 101 A
        \\HETATM O O  A HOH C . 5.0 0.0 0.0 0.60 102 A
        \\HETATM O O  B HOH C . 6.0 0.0 0.0 0.40 102 A
        \\HETATM O O  B HOH C . 7.0 0.0 0.0 0.50 103 A
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    parser.atom_only = false;
    parser.use_auth_chain = true;
    var input = try parser.parse(source);
    defer input.deinit();

    // Only the B alternates of the ligand and of water 102 are dropped.
    try std.testing.expectEqualSlices(f64, &.{ 1.0, 2.0, 4.0, 5.0, 7.0 }, input.x);
    try std.testing.expectEqualSlices(i32, &.{ 12, 2, 101, 102, 103 }, input.residue_num.?);
}

test "parse mmCIF auth chains fall back to label_seq_id without a usable auth_seq_id" {
    const source =
        \\data_TEST
        \\
    ++ test_header_auth_chain ++
        \\ATOM   C CA GLY A 5 1.0 0.0 0.0 25 A
        \\ATOM   C CA ALA A 6 2.0 0.0 0.0 ?  A
        \\ATOM   C CA SER A 7 3.0 0.0 0.0 .  A
        \\ATOM   C CA THR A 8 4.0 0.0 0.0 8x A
        \\HETATM O O  HOH B . 5.0 0.0 0.0 ?  A
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    parser.atom_only = false;
    parser.use_auth_chain = true;
    var input = try parser.parse(source);
    defer input.deinit();

    // Null and non-integer auth_seq_id values fall back to label_seq_id, and
    // a row with neither number gets 0.
    try std.testing.expectEqualSlices(i32, &.{ 25, 6, 7, 8, 0 }, input.residue_num.?);

    // Without an auth_seq_id column every row keeps label_seq_id.
    const label_only_source =
        \\data_TEST
        \\loop_
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_seq_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\_atom_site.auth_asym_id
        \\C CA GLY 5 1.0 0.0 0.0 A
        \\C CA ALA 6 2.0 0.0 0.0 A
        \\#
    ;
    var label_only_input = try parser.parse(label_only_source);
    defer label_only_input.deinit();

    try std.testing.expectEqualSlices(i32, &.{ 5, 6 }, label_only_input.residue_num.?);
}

test "parse mmCIF auth chains keep a water apart from a polymer residue with its label number" {
    // The polymer GLY has label_seq_id 21 and auth_seq_id 1. Water 21 shares
    // its auth chain, so label numbering for the polymer would make them
    // one residue in per-residue output.
    const source =
        \\data_TEST
        \\
    ++ test_header_auth_chain ++
        \\ATOM   N N  GLY A 21 1.0 0.0 0.0 1  A
        \\ATOM   C CA GLY A 21 2.0 0.0 0.0 1  A
        \\ATOM   C C  GLY A 21 3.0 0.0 0.0 1  A
        \\ATOM   O O  GLY A 21 4.0 0.0 0.0 1  A
        \\HETATM O O  HOH B .  5.0 0.0 0.0 21 A
        \\HETATM O O  HOH B .  6.0 0.0 0.0 22 A
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    parser.atom_only = false;
    parser.use_auth_chain = true;
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqualSlices(i32, &.{ 1, 1, 1, 1, 21, 22 }, input.residue_num.?);

    const atom_areas = [_]f64{ 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 };
    var residues = try @import("analysis.zig").aggregateByResidue(std.testing.allocator, input, &atom_areas);
    defer residues.deinit();

    try std.testing.expectEqual(@as(usize, 3), residues.residues.len);
    try std.testing.expectEqualStrings("GLY", residues.residues[0].residue_name.slice());
    try std.testing.expectEqual(@as(i32, 1), residues.residues[0].residue_num);
    try std.testing.expectEqual(@as(usize, 4), residues.residues[0].atom_count);
    try std.testing.expectEqualStrings("HOH", residues.residues[1].residue_name.slice());
    try std.testing.expectEqual(@as(i32, 21), residues.residues[1].residue_num);
    try std.testing.expectEqual(@as(usize, 1), residues.residues[1].atom_count);
    try std.testing.expectEqual(@as(i32, 22), residues.residues[2].residue_num);
}

test "parse mmCIF keeps insertion-code residues apart with label and auth numbering" {
    // Residues 10, 10A and 10B: one auth_seq_id, three insertion codes, and
    // label_seq_id 10, 11 and 12. Residue 10A has two alternates.
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_alt_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_asym_id
        \\_atom_site.label_seq_id
        \\_atom_site.pdbx_PDB_ins_code
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\_atom_site.occupancy
        \\_atom_site.auth_seq_id
        \\_atom_site.auth_asym_id
        \\ATOM C CA . GLY A 10 ? 1.0 0.0 0.0 1.00 10 A
        \\ATOM C CA A GLY A 11 A 2.0 0.0 0.0 0.60 10 A
        \\ATOM C CA B GLY A 11 A 3.0 0.0 0.0 0.40 10 A
        \\ATOM C CA . GLY A 12 B 4.0 0.0 0.0 1.00 10 A
        \\#
    ;

    for ([_]bool{ false, true }) |use_auth_chain| {
        var parser = MmcifParser.init(std.testing.allocator);
        parser.use_auth_chain = use_auth_chain;
        var input = try parser.parse(source);
        defer input.deinit();

        // Only the B alternate of residue 10A is dropped.
        try std.testing.expectEqualSlices(f64, &.{ 1.0, 2.0, 4.0 }, input.x);
        const expected_nums: []const i32 = if (use_auth_chain) &.{ 10, 10, 10 } else &.{ 10, 11, 12 };
        try std.testing.expectEqualSlices(i32, expected_nums, input.residue_num.?);
        try std.testing.expectEqualStrings("", input.insertion_code.?[0].slice());
        try std.testing.expectEqualStrings("A", input.insertion_code.?[1].slice());
        try std.testing.expectEqualStrings("B", input.insertion_code.?[2].slice());

        const atom_areas = [_]f64{ 1.0, 1.0, 1.0 };
        var residues = try @import("analysis.zig").aggregateByResidue(std.testing.allocator, input, &atom_areas);
        defer residues.deinit();
        try std.testing.expectEqual(@as(usize, 3), residues.residues.len);
    }
}

test "parse mmCIF numbers a row 0 when label_seq_id and auth_seq_id are both null" {
    const source =
        \\data_TEST
        \\loop_
        \\_atom_site.group_PDB
        \\_atom_site.type_symbol
        \\_atom_site.label_atom_id
        \\_atom_site.label_comp_id
        \\_atom_site.label_asym_id
        \\_atom_site.label_seq_id
        \\_atom_site.Cartn_x
        \\_atom_site.Cartn_y
        \\_atom_site.Cartn_z
        \\_atom_site.auth_seq_id
        \\HETATM O O HOH B . 1.0 0.0 0.0 ?
        \\HETATM O O HOH B ? 2.0 0.0 0.0 .
        \\HETATM O O HOH B . 3.0 0.0 0.0 7
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    parser.atom_only = false;
    var input = try parser.parse(source);
    defer input.deinit();

    // The fallback is per row: only the rows without any number get 0.
    try std.testing.expectEqualSlices(i32, &.{ 0, 0, 7 }, input.residue_num.?);
}

test "parse with hydrogen filter (default skip_hydrogens=true)" {
    const source =
        \\data_TEST
        \\
    ++ test_header_comp_group ++
        \\1 N N   ALA ATOM 10.0 20.0 30.0
        \\2 C CA  ALA ATOM 11.0 21.0 31.0
        \\3 H H   ALA ATOM 12.0 22.0 32.0
        \\4 H HB  ALA ATOM 13.0 23.0 33.0
        \\5 O O   ALA ATOM 14.0 24.0 34.0
        \\#
    ;

    // Default: skip_hydrogens=true -> H atoms excluded
    var parser = MmcifParser.init(std.testing.allocator);
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 3), input.atomCount()); // N, CA, O

    // Include hydrogens
    var parser2 = MmcifParser.init(std.testing.allocator);
    parser2.skip_hydrogens = false;
    var input2 = try parser2.parse(source);
    defer input2.deinit();

    try std.testing.expectEqual(@as(usize, 5), input2.atomCount()); // All atoms
}

test "parse with deuterium filter" {
    const source =
        \\data_TEST
        \\
    ++ test_header_atom_comp ++
        \\1 N N  ALA 10.0 20.0 30.0
        \\2 D D  ALA 11.0 21.0 31.0
        \\3 C CA ALA 12.0 22.0 32.0
        \\#
    ;

    // Default: skip_hydrogens=true also skips deuterium (D)
    var parser = MmcifParser.init(std.testing.allocator);
    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 2), input.atomCount()); // N, CA
}

test "eqlIgnoreCase" {
    try std.testing.expect(eqlIgnoreCase("Cartn_x", "CARTN_X"));
    try std.testing.expect(eqlIgnoreCase("cartn_x", "Cartn_x"));
    try std.testing.expect(!eqlIgnoreCase("Cartn_x", "Cartn_y"));
    try std.testing.expect(!eqlIgnoreCase("short", "longer"));
}

test "startsWithIgnoreCase" {
    try std.testing.expect(startsWithIgnoreCase("_atom_site.Cartn_x", "_atom_site."));
    try std.testing.expect(startsWithIgnoreCase("_ATOM_SITE.Cartn_x", "_atom_site."));
    try std.testing.expect(startsWithIgnoreCase("_Atom_Site.Cartn_x", "_atom_site."));
    try std.testing.expect(!startsWithIgnoreCase("_cell.length_a", "_atom_site."));
    try std.testing.expect(!startsWithIgnoreCase("_atom", "_atom_site."));
}

test "fuzz mmcif parser" {
    try std.testing.fuzz({}, struct {
        fn testOne(_: void, smith: *std.testing.Smith) !void {
            const input = smith.in orelse return;
            var parser = MmcifParser.init(std.testing.allocator);
            defer parser.deinitCcd();
            var result = parser.parse(input) catch return;
            result.deinit();
        }
    }.testOne, .{
        .corpus = &.{
            "data_TEST\nloop_\n_atom_site.id\n_atom_site.type_symbol\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n1 C 10.0 20.0 30.0\n#\n",
            "data_TEST\nloop_\n_atom_site.id\n_atom_site.type_symbol\n_atom_site.label_atom_id\n_atom_site.label_comp_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n_atom_site.Cartn_z\n1 C CA ALA 10.0 20.0 30.0\n2 N N ALA 11.0 21.0 31.0\n#\n",
            "data_TEST\nloop_\n_cell.length_a\n_cell.length_b\n10.0 20.0\n#\n",
        },
    });
}

test "parse mmCIF with inline CCD data" {
    // A mmCIF file containing both _chem_comp_atom/_chem_comp_bond AND _atom_site loops
    const source =
        \\data_TEST
        \\#
        \\loop_
        \\_chem_comp_atom.comp_id
        \\_chem_comp_atom.atom_id
        \\_chem_comp_atom.type_symbol
        \\_chem_comp_atom.pdbx_aromatic_flag
        \\_chem_comp_atom.pdbx_leaving_atom_flag
        \\ALA N   N N N
        \\ALA CA  C N N
        \\ALA C   C N N
        \\ALA O   O N N
        \\ALA CB  C N N
        \\ALA OXT O N Y
        \\#
        \\loop_
        \\_chem_comp_bond.comp_id
        \\_chem_comp_bond.atom_id_1
        \\_chem_comp_bond.atom_id_2
        \\_chem_comp_bond.value_order
        \\ALA N   CA  SING
        \\ALA CA  C   SING
        \\ALA CA  CB  SING
        \\ALA C   O   DOUB
        \\ALA C   OXT SING
        \\#
        \\
    ++ test_header_comp_group ++
        \\1 N N  ALA ATOM 10.0 20.0 30.0
        \\2 C CA ALA ATOM 11.0 21.0 31.0
        \\3 C C  ALA ATOM 12.0 22.0 32.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    defer parser.deinitCcd();
    var input = try parser.parse(source);
    defer input.deinit();

    // Verify atom_site parsing works as normal
    try std.testing.expectEqual(@as(usize, 3), input.atomCount());
    try std.testing.expectApproxEqAbs(@as(f64, 10.0), input.x[0], 0.001);

    // Verify inline CCD was parsed
    const ccd = parser.getInlineCcd();
    try std.testing.expect(ccd != null);
    try std.testing.expectEqual(@as(usize, 1), ccd.?.count());

    const comp = ccd.?.get("ALA");
    try std.testing.expect(comp != null);
    try std.testing.expectEqual(@as(usize, 6), comp.?.atoms.len);
    try std.testing.expectEqual(@as(usize, 5), comp.?.bonds.len);

    // Verify OXT is a leaving atom
    var found_oxt = false;
    for (comp.?.atoms) |atom| {
        if (std.mem.eql(u8, atom.atomIdSlice(), "OXT")) {
            try std.testing.expect(atom.leaving);
            found_oxt = true;
        }
    }
    try std.testing.expect(found_oxt);
}

test "parse mmCIF without inline CCD — getInlineCcd returns null" {
    const source =
        \\data_TEST
        \\#
        \\
    ++ test_header_atom_comp ++
        \\1 C CA ALA 10.0 20.0 30.0
        \\2 N N  ALA 11.0 21.0 31.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    defer parser.deinitCcd();
    var input = try parser.parse(source);
    defer input.deinit();

    // No CCD loops present, so inline_ccd should be null
    try std.testing.expect(parser.getInlineCcd() == null);

    // Normal parsing still works
    try std.testing.expectEqual(@as(usize, 2), input.atomCount());
}

test "parse mmCIF with inline CCD after atom_site" {
    // CCD loops come AFTER the _atom_site loop
    const source =
        \\data_TEST
        \\#
        \\
    ++ test_header_comp_group ++
        \\1 N N  GLY ATOM 10.0 20.0 30.0
        \\2 C CA GLY ATOM 11.0 21.0 31.0
        \\#
        \\loop_
        \\_chem_comp_atom.comp_id
        \\_chem_comp_atom.atom_id
        \\_chem_comp_atom.type_symbol
        \\GLY N  N
        \\GLY CA C
        \\GLY C  C
        \\GLY O  O
        \\#
        \\loop_
        \\_chem_comp_bond.comp_id
        \\_chem_comp_bond.atom_id_1
        \\_chem_comp_bond.atom_id_2
        \\_chem_comp_bond.value_order
        \\GLY N  CA SING
        \\GLY CA C  SING
        \\GLY C  O  DOUB
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    defer parser.deinitCcd();
    var input = try parser.parse(source);
    defer input.deinit();

    // Atom coordinates parsed correctly
    try std.testing.expectEqual(@as(usize, 2), input.atomCount());
    try std.testing.expectApproxEqAbs(@as(f64, 10.0), input.x[0], 0.001);

    // CCD data parsed even though it was after atom_site
    const ccd = parser.getInlineCcd();
    try std.testing.expect(ccd != null);
    try std.testing.expectEqual(@as(usize, 1), ccd.?.count());

    const comp = ccd.?.get("GLY");
    try std.testing.expect(comp != null);
    try std.testing.expectEqual(@as(usize, 4), comp.?.atoms.len);
    try std.testing.expectEqual(@as(usize, 3), comp.?.bonds.len);
}

test "parse mmCIF can skip inline CCD extraction" {
    const source =
        \\data_TEST
        \\#
        \\loop_
        \\_chem_comp_atom.comp_id
        \\_chem_comp_atom.atom_id
        \\_chem_comp_atom.type_symbol
        \\LIG C1 C
        \\LIG O1 O
        \\#
        \\
    ++ test_header_comp_group ++
        \\1 C C1 LIG ATOM 10.0 20.0 30.0
        \\2 O O1 LIG ATOM 11.0 21.0 31.0
        \\#
    ;

    var parser = MmcifParser.init(std.testing.allocator);
    parser.parse_inline_ccd = false;
    defer parser.deinitCcd();

    var input = try parser.parse(source);
    defer input.deinit();

    try std.testing.expectEqual(@as(usize, 2), input.atomCount());
    try std.testing.expect(parser.getInlineCcd() == null);
}
