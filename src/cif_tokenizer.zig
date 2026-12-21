//! CIF (Crystallographic Information File) Tokenizer.
//!
//! This module provides a simple tokenizer for parsing CIF/mmCIF files.
//! It handles the basic CIF syntax elements needed for atom_site extraction.
//!
//! CIF Syntax Elements:
//! - `data_<name>` - Data block declaration
//! - `loop_` - Loop block declaration
//! - `_category.field` - Tag names
//! - Values: unquoted, single-quoted, double-quoted, or semicolon-delimited
//! - Comments: lines starting with #
//!
//! Reference: https://www.iucr.org/resources/cif/spec/version1.1/cifsyntax

const std = @import("std");
const builtin = @import("builtin");

inline fn boolVecToU64(v: @Vector(64, bool)) u64 {
    if (builtin.zig_backend == .stage2_llvm) {
        return @bitCast(@as(@Vector(64, u1), @intFromBool(v)));
    }
    var mask: u64 = 0;
    inline for (0..64) |i| {
        if (v[i]) mask |= @as(u64, 1) << i;
    }
    return mask;
}

/// Token types for CIF parsing
pub const Token = union(enum) {
    /// Data block declaration: data_<name>
    data_block: []const u8,
    /// Loop declaration: loop_
    loop,
    /// Save frame begin: save_<name> (not commonly used in mmCIF)
    save_begin: []const u8,
    /// Save frame end: save_
    save_end,
    /// Tag name: _category.field
    tag: []const u8,
    /// Value (string, number, or special value like . or ?)
    value: []const u8,
    /// End of file
    eof,
    /// Error token with message
    err: []const u8,

    /// Check if this is a value token
    pub fn isValue(self: Token) bool {
        return self == .value;
    }

    /// Check if this is a tag token
    pub fn isTag(self: Token) bool {
        return self == .tag;
    }

    /// Get the string value if this is a value or tag token
    pub fn getString(self: Token) ?[]const u8 {
        return switch (self) {
            .value => |v| v,
            .tag => |t| t,
            .data_block => |d| d,
            .save_begin => |s| s,
            else => null,
        };
    }
};

/// CIF Tokenizer
pub const Tokenizer = struct {
    source: []const u8,
    pos: usize,
    line: usize,
    col: usize,

    /// Initialize tokenizer with source text
    pub fn init(source: []const u8) Tokenizer {
        return .{
            .source = source,
            .pos = 0,
            .line = 1,
            .col = 1,
        };
    }

    /// Get the next token
    pub fn next(self: *Tokenizer) Token {
        self.skipWhitespaceAndComments();

        if (self.pos >= self.source.len) {
            return .eof;
        }

        const c = self.source[self.pos];

        // Check for semicolon text block (must be at beginning of line)
        if (c == ';' and self.col == 1) {
            return self.readSemicolonText();
        }

        // Check for quoted strings
        if (c == '\'' or c == '"') {
            return self.readQuotedString(c);
        }

        // Check for keywords and tags
        if (c == '_') {
            return self.readTag();
        }

        if (c == 'd' or c == 'D') {
            if (self.matchKeyword("data_")) {
                return self.readDataBlock();
            }
        }

        if (c == 'l' or c == 'L') {
            if (self.matchKeyword("loop_") and
                (self.pos + 5 == self.source.len or isWhitespace(self.source[self.pos + 5])))
            {
                self.pos += 5;
                self.col += 5;
                return .loop;
            }
        }

        if (c == 's' or c == 'S') {
            if (self.matchKeyword("save_")) {
                return self.readSaveFrame();
            }
        }

        // Otherwise, read as unquoted value
        return self.readUnquotedValue();
    }

    /// The next token when it is an unquoted value that can be told from its
    /// first bytes, the same value `next` would return; null otherwise, with
    /// the tokenizer left where it was, for the caller to call `next`.
    ///
    /// Null covers the end of the source, comments, quoted strings, text
    /// blocks, tags and anything that could be a `data_`, `loop_` or `save_`
    /// keyword (those have `_` as fifth byte).
    pub fn nextPlainValue(self: *Tokenizer) ?[]const u8 {
        const source = self.source;
        var pos = self.pos;
        var line = self.line;
        var col = self.col;
        while (pos < source.len) {
            const c = source[pos];
            if (c == ' ' or c == '\t' or c == '\r') {
                pos += 1;
                col += 1;
            } else if (c == '\n') {
                pos += 1;
                line += 1;
                col = 1;
            } else break;
        }
        if (pos >= source.len) return null;

        switch (source[pos]) {
            '#', '\'', '"', '_' => return null,
            ';' => if (col == 1) return null,
            'd', 'D', 'l', 'L', 's', 'S' => if (pos + 4 < source.len and source[pos + 4] == '_') return null,
            else => {},
        }

        var end = pos + 1;
        while (end < source.len and !whitespace[source[end]]) end += 1;
        self.pos = end;
        self.line = line;
        self.col = col + (end - pos);
        return source[pos..end];
    }

    /// Read plain values (see `nextPlainValue`) into `out` until it is full
    /// or the next token is not one, and return how many were read. The
    /// tokenizer is left after the last value read or in the whitespace that
    /// follows it.
    ///
    /// The source is taken 64 bytes at a time: one comparison gives the
    /// whitespace positions of a block as a bit mask, and the values are the
    /// runs between them.
    pub fn nextPlainValues(self: *Tokenizer, out: [][]const u8) usize {
        const source = self.source;
        const Block = @Vector(block_len, u8);
        var n: usize = 0;

        // A block is read whole, and a value that starts in it may be checked
        // for a keyword four bytes on
        blocks: while (n < out.len and self.pos + block_len + 4 <= source.len) {
            const base = self.pos;
            const block: Block = source[base..][0..block_len].*;
            const is_newline = block == @as(Block, @splat('\n'));
            const is_other_blank = (block == @as(Block, @splat(' '))) | (block == @as(Block, @splat('\t'))) | (block == @as(Block, @splat('\r')));
            const newlines: u64 = boolVecToU64(is_newline);
            const blank: u64 = boolVecToU64(is_newline | is_other_blank);

            // Bytes of the block consumed so far
            var used: usize = 0;
            var stop = false;
            while (n < out.len) {
                const rest = ~blank >> @intCast(used);
                if (rest == 0) {
                    // Only whitespace is left in the block
                    used = block_len;
                    break;
                }
                const start = used + @ctz(rest);
                const after = blank >> @intCast(start);
                if (after == 0) {
                    // The value runs to the end of the block
                    if (start == 0) break :blocks;
                    used = start;
                    break;
                }
                const end = start + @ctz(after);

                const first = source[base + start];
                const class = start_class[first];
                if (class != .plain) {
                    stop = switch (class) {
                        .plain => unreachable,
                        .other => true,
                        .keyword => source[base + start + 4] == '_',
                        .semicolon => base + start == 0 or source[base + start - 1] == '\n',
                    };
                    if (stop) {
                        used = start;
                        break;
                    }
                }
                out[n] = source[base + start .. base + end];
                n += 1;
                used = end;
            }

            // Line and column after the consumed bytes
            const consumed_mask: u64 = if (used == block_len) ~@as(u64, 0) else (@as(u64, 1) << @intCast(used)) - 1;
            const consumed_newlines = newlines & consumed_mask;
            if (consumed_newlines != 0) {
                self.line += @popCount(consumed_newlines);
                self.col = used - (63 - @as(usize, @clz(consumed_newlines)));
            } else {
                self.col += used;
            }
            self.pos = base + used;
            if (stop) return n;
        }

        // The end of the source, and values of a block or longer
        while (n < out.len) {
            out[n] = self.nextPlainValue() orelse break;
            n += 1;
        }
        return n;
    }

    /// Skip plain values (see `nextPlainValue`) until the next token is not
    /// one, and return how many were skipped: what calling `nextPlainValue`
    /// until it returns null does, without looking at each value. The
    /// tokenizer is left at the token that ended the run or in the whitespace
    /// before it.
    ///
    /// A 64-byte block in which no value starts with a byte that could make
    /// it something else is passed over as a whole.
    pub fn skipPlainValues(self: *Tokenizer) usize {
        const source = self.source;
        const Block = @Vector(block_len, u8);
        var n: usize = 0;
        // Whether `pos` is known to be between two tokens. It is on entry and
        // after a value read on its own; a block passed over as a whole may
        // end inside a value.
        var between_tokens = true;

        while (self.pos + block_len + 4 <= source.len) {
            const base = self.pos;
            const block: Block = source[base..][0..block_len].*;
            const is_newline = block == @as(Block, @splat('\n'));
            const is_other_blank = (block == @as(Block, @splat(' '))) | (block == @as(Block, @splat('\t'))) | (block == @as(Block, @splat('\r')));
            const newlines: u64 = boolVecToU64(is_newline);
            const blank: u64 = boolVecToU64(is_newline | is_other_blank);

            // A value starts at a byte that follows whitespace, and at the
            // first byte of the block when the tokenizer is between tokens
            const after_blank = between_tokens or whitespace[source[base - 1]];
            const starts = ~blank & ((blank << 1) | @intFromBool(after_blank));

            // Starts that need a closer look: comments, quotes and tags, a
            // semicolon at the start of a line, and a keyword letter with `_`
            // four bytes on (unknown for the last four bytes of the block)
            const lower = block | @as(Block, @splat(0x20));
            const is_keyword_letter = (lower == @as(Block, @splat('d'))) | (lower == @as(Block, @splat('l'))) | (lower == @as(Block, @splat('s')));
            const is_underscore = block == @as(Block, @splat('_'));
            const is_other_start = (block == @as(Block, @splat('#'))) | (block == @as(Block, @splat('\''))) | (block == @as(Block, @splat('"'))) | is_underscore;
            const underscores: u64 = boolVecToU64(is_underscore);
            const keyword_letters: u64 = boolVecToU64(is_keyword_letter);
            const semicolons: u64 = boolVecToU64(block == @as(Block, @splat(';')));
            const after_newline = base == 0 or source[base - 1] == '\n';
            const unclear = boolVecToU64(is_other_start) |
                (keyword_letters & ((underscores >> 4) | (@as(u64, 0xF) << 60))) |
                (semicolons & ((newlines << 1) | @intFromBool(after_newline)));
            const stops = starts & unclear;

            const used: usize = if (stops == 0) block_len else @ctz(stops);
            const consumed_mask: u64 = if (used == block_len) ~@as(u64, 0) else (@as(u64, 1) << @intCast(used)) - 1;
            n += @popCount(starts & consumed_mask);
            const consumed_newlines = newlines & consumed_mask;
            if (consumed_newlines != 0) {
                self.line += @popCount(consumed_newlines);
                self.col = used - (63 - @as(usize, @clz(consumed_newlines)));
            } else {
                self.col += used;
            }
            self.pos = base + used;

            between_tokens = stops != 0;
            if (stops != 0) {
                // At the start of a token that may or may not be a plain value
                if (self.nextPlainValue() == null) return n;
                n += 1;
            }
        }

        // The last block may have ended inside a value: finish it
        if (!between_tokens and !whitespace[source[self.pos - 1]]) {
            const start = self.pos;
            while (self.pos < source.len and !whitespace[source[self.pos]]) self.pos += 1;
            self.col += self.pos - start;
        }
        while (self.nextPlainValue() != null) n += 1;
        return n;
    }

    const block_len = 64;

    /// What the first byte of a token says about it.
    const StartClass = enum(u8) {
        /// An unquoted value
        plain,
        /// A keyword if the fifth byte is `_`, else an unquoted value
        keyword,
        /// A text block at the start of a line, else an unquoted value
        semicolon,
        /// A comment, quoted string or tag
        other,
    };

    const start_class: [256]StartClass = blk: {
        var table: [256]StartClass = @splat(.plain);
        for ("dDlLsS") |c| table[c] = .keyword;
        for ("#'\"_") |c| table[c] = .other;
        table[';'] = .semicolon;
        break :blk table;
    };

    const whitespace: [256]bool = blk: {
        var table: [256]bool = @splat(false);
        for (" \t\r\n") |c| table[c] = true;
        break :blk table;
    };

    /// A token and the bytes of the source it was read from
    pub const Spanned = struct {
        token: Token,
        /// Offset of the first byte of the token, including an opening
        /// quote or semicolon
        start: usize,
        /// Offset just past the token, including a closing quote or semicolon
        end: usize,
    };

    /// Get the next token together with its position in the source
    pub fn nextSpanned(self: *Tokenizer) Spanned {
        self.skipWhitespaceAndComments();
        const start = self.pos;
        const token = self.next();
        return .{ .token = token, .start = start, .end = self.pos };
    }

    /// Skip whitespace and comments
    fn skipWhitespaceAndComments(self: *Tokenizer) void {
        while (self.pos < self.source.len) {
            const c = self.source[self.pos];

            if (c == ' ' or c == '\t' or c == '\r') {
                self.pos += 1;
                self.col += 1;
            } else if (c == '\n') {
                self.pos += 1;
                self.line += 1;
                self.col = 1;
            } else if (c == '#') {
                // Skip comment until end of line
                while (self.pos < self.source.len and self.source[self.pos] != '\n') {
                    self.pos += 1;
                }
            } else {
                break;
            }
        }
    }

    /// Check if remaining source matches a keyword (case-insensitive)
    fn matchKeyword(self: *Tokenizer, keyword: []const u8) bool {
        if (self.pos + keyword.len > self.source.len) {
            return false;
        }

        for (keyword, 0..) |kc, i| {
            const sc = self.source[self.pos + i];
            if (std.ascii.toLower(sc) != std.ascii.toLower(kc)) {
                return false;
            }
        }
        return true;
    }

    /// Read a data block name: data_<name>
    fn readDataBlock(self: *Tokenizer) Token {
        self.pos += 5; // skip "data_"
        self.col += 5;

        const start = self.pos;
        var end = start;
        while (end < self.source.len) {
            const c = self.source[end];
            if (isWhitespace(c)) break;
            end += 1;
        }
        self.col += end - self.pos;
        self.pos = end;

        return .{ .data_block = self.source[start..self.pos] };
    }

    /// Read a save frame: save_<name> or save_ (end)
    fn readSaveFrame(self: *Tokenizer) Token {
        self.pos += 5; // skip "save_"
        self.col += 5;

        const start = self.pos;
        var end = start;
        while (end < self.source.len) {
            const c = self.source[end];
            if (isWhitespace(c)) break;
            end += 1;
        }
        self.col += end - self.pos;
        self.pos = end;

        if (start == self.pos) {
            return .save_end;
        }
        return .{ .save_begin = self.source[start..self.pos] };
    }

    /// Read a tag: _category.field
    fn readTag(self: *Tokenizer) Token {
        const start = self.pos;
        var end = self.pos + 1; // skip '_'
        while (end < self.source.len) {
            const c = self.source[end];
            if (isWhitespace(c)) break;
            end += 1;
        }
        self.col += end - self.pos;
        self.pos = end;

        return .{ .tag = self.source[start..self.pos] };
    }

    /// Read a quoted string (single or double quotes)
    fn readQuotedString(self: *Tokenizer, quote: u8) Token {
        self.pos += 1; // skip opening quote
        self.col += 1;

        const start = self.pos;

        while (self.pos < self.source.len) {
            const c = self.source[self.pos];

            if (c == quote) {
                // Check if quote is at end of token (followed by whitespace or EOF)
                const next_pos = self.pos + 1;
                if (next_pos >= self.source.len or isWhitespace(self.source[next_pos])) {
                    const value = self.source[start..self.pos];
                    self.pos += 1; // skip closing quote
                    self.col += 1;
                    return .{ .value = value };
                }
            }

            if (c == '\n') {
                self.line += 1;
                self.col = 1;
            } else {
                self.col += 1;
            }
            self.pos += 1;
        }

        // Unterminated string
        return .{ .err = "Unterminated quoted string" };
    }

    /// Read semicolon-delimited text block. Per the CIF specification the
    /// value starts right after the opening semicolon (the rest of that line
    /// belongs to it) and ends before the line break that precedes the
    /// closing semicolon, so `;A\n;` is `A`.
    fn readSemicolonText(self: *Tokenizer) Token {
        self.pos += 1; // skip opening semicolon
        self.col += 1;

        const start = self.pos;

        // Find closing semicolon at beginning of line
        while (self.pos < self.source.len) {
            if (self.col == 1 and self.source[self.pos] == ';') {
                // The character before a semicolon in column 1 is the line break
                var end = self.pos - 1;
                if (end > start and self.source[end - 1] == '\r') end -= 1;
                const value = self.source[start..end];
                self.pos += 1; // skip closing semicolon
                self.col += 1;
                return .{ .value = value };
            }

            if (self.source[self.pos] == '\n') {
                self.line += 1;
                self.col = 1;
            } else {
                self.col += 1;
            }
            self.pos += 1;
        }

        // Unterminated text block
        return .{ .err = "Unterminated semicolon text block" };
    }

    /// Read an unquoted value
    fn readUnquotedValue(self: *Tokenizer) Token {
        const start = self.pos;

        var end = start;
        while (end < self.source.len) {
            const c = self.source[end];
            if (isWhitespace(c)) break;
            end += 1;
        }
        self.col += end - self.pos;
        self.pos = end;

        return .{ .value = self.source[start..self.pos] };
    }

    /// Check if character is whitespace
    fn isWhitespace(c: u8) bool {
        return c == ' ' or c == '\t' or c == '\r' or c == '\n';
    }

    /// Get current line number (1-based)
    pub fn getLine(self: *const Tokenizer) usize {
        return self.line;
    }

    /// Get current column number (1-based)
    pub fn getColumn(self: *const Tokenizer) usize {
        return self.col;
    }
};

/// Check if a value is the CIF "inapplicable" marker
pub inline fn isInapplicable(value: []const u8) bool {
    return value.len == 1 and value[0] == '.';
}

/// Check if a value is the CIF "unknown" marker
pub inline fn isUnknown(value: []const u8) bool {
    return value.len == 1 and value[0] == '?';
}

/// Check if a value is null (either . or ?)
pub inline fn isNull(value: []const u8) bool {
    return isInapplicable(value) or isUnknown(value);
}

// ============================================================================
// Tests
// ============================================================================

test "tokenize data block" {
    var tok = Tokenizer.init("data_1ABC");
    const token = tok.next();
    try std.testing.expectEqual(Token.data_block, std.meta.activeTag(token));
    try std.testing.expectEqualStrings("1ABC", token.data_block);
    try std.testing.expectEqual(Token.eof, std.meta.activeTag(tok.next()));
}

test "tokenize loop" {
    var tok = Tokenizer.init("loop_");
    try std.testing.expectEqual(Token.loop, tok.next());
    try std.testing.expectEqual(Token.eof, std.meta.activeTag(tok.next()));
}

test "loop_ prefix followed by non-whitespace is an unquoted value" {
    var tok = Tokenizer.init("loop_1 loop_foo loop_");
    try std.testing.expectEqualStrings("loop_1", tok.next().value);
    try std.testing.expectEqualStrings("loop_foo", tok.next().value);
    try std.testing.expectEqual(Token.loop, tok.next());
    try std.testing.expectEqual(Token.eof, std.meta.activeTag(tok.next()));
}

test "tokenize tag" {
    var tok = Tokenizer.init("_atom_site.Cartn_x");
    const token = tok.next();
    try std.testing.expectEqual(Token.tag, std.meta.activeTag(token));
    try std.testing.expectEqualStrings("_atom_site.Cartn_x", token.tag);
}

test "tokenize unquoted value" {
    var tok = Tokenizer.init("123.456");
    const token = tok.next();
    try std.testing.expectEqual(Token.value, std.meta.activeTag(token));
    try std.testing.expectEqualStrings("123.456", token.value);
}

test "tokenize single quoted string" {
    var tok = Tokenizer.init("'hello world'");
    const token = tok.next();
    try std.testing.expectEqual(Token.value, std.meta.activeTag(token));
    try std.testing.expectEqualStrings("hello world", token.value);
}

test "tokenize double quoted string" {
    var tok = Tokenizer.init("\"test value\"");
    const token = tok.next();
    try std.testing.expectEqual(Token.value, std.meta.activeTag(token));
    try std.testing.expectEqualStrings("test value", token.value);
}

test "tokenize semicolon text" {
    const source =
        \\;first line
        \\second line
        \\;
    ;
    var tok = Tokenizer.init(source);
    const token = tok.next();
    try std.testing.expectEqual(Token.value, std.meta.activeTag(token));
    try std.testing.expectEqualStrings("first line\nsecond line", token.value);
}

test "semicolon text follows the CIF specification" {
    var single = Tokenizer.init(";A\n;\n");
    try std.testing.expectEqualStrings("A", single.next().value);

    var empty = Tokenizer.init(";\n;\n");
    try std.testing.expectEqualStrings("", empty.next().value);

    var crlf = Tokenizer.init(";A\r\nB\r\n;\r\n");
    try std.testing.expectEqualStrings("A\r\nB", crlf.next().value);

    // A semicolon that is not in column 1 does not close the block
    var inner = Tokenizer.init(";A\nB;C\n;\n");
    try std.testing.expectEqualStrings("A\nB;C", inner.next().value);

    var open = Tokenizer.init(";A\nB\n");
    try std.testing.expectEqual(Token.err, std.meta.activeTag(open.next()));
}

test "skip comments" {
    var tok = Tokenizer.init("# comment\ndata_TEST");
    const token = tok.next();
    try std.testing.expectEqual(Token.data_block, std.meta.activeTag(token));
    try std.testing.expectEqualStrings("TEST", token.data_block);
}

test "tokenize multiple tokens" {
    var tok = Tokenizer.init(
        \\data_TEST
        \\loop_
        \\_atom_site.id
        \\_atom_site.type_symbol
        \\1 C
        \\2 N
    );

    // data_TEST
    var token = tok.next();
    try std.testing.expectEqual(Token.data_block, std.meta.activeTag(token));
    try std.testing.expectEqualStrings("TEST", token.data_block);

    // loop_
    try std.testing.expectEqual(Token.loop, tok.next());

    // _atom_site.id
    token = tok.next();
    try std.testing.expectEqual(Token.tag, std.meta.activeTag(token));
    try std.testing.expectEqualStrings("_atom_site.id", token.tag);

    // _atom_site.type_symbol
    token = tok.next();
    try std.testing.expectEqual(Token.tag, std.meta.activeTag(token));
    try std.testing.expectEqualStrings("_atom_site.type_symbol", token.tag);

    // Values: 1 C 2 N
    token = tok.next();
    try std.testing.expectEqualStrings("1", token.value);
    token = tok.next();
    try std.testing.expectEqualStrings("C", token.value);
    token = tok.next();
    try std.testing.expectEqualStrings("2", token.value);
    token = tok.next();
    try std.testing.expectEqualStrings("N", token.value);

    try std.testing.expectEqual(Token.eof, std.meta.activeTag(tok.next()));
}

test "special values" {
    try std.testing.expect(isInapplicable("."));
    try std.testing.expect(!isInapplicable("?"));
    try std.testing.expect(isUnknown("?"));
    try std.testing.expect(!isUnknown("."));
    try std.testing.expect(isNull("."));
    try std.testing.expect(isNull("?"));
    try std.testing.expect(!isNull("value"));
}

test "case insensitive keywords" {
    var tok = Tokenizer.init("DATA_test LOOP_");
    const token = tok.next();
    try std.testing.expectEqual(Token.data_block, std.meta.activeTag(token));
    try std.testing.expectEqualStrings("test", token.data_block);
    try std.testing.expectEqual(Token.loop, tok.next());
}

test "quoted string with embedded quote char" {
    // In CIF, quotes inside quoted strings work if not followed by whitespace
    var tok = Tokenizer.init("'it''s ok'");
    const token = tok.next();
    try std.testing.expectEqual(Token.value, std.meta.activeTag(token));
    // The embedded '' is kept as-is
    try std.testing.expectEqualStrings("it''s ok", token.value);
}

test "fuzz tokenizer" {
    try std.testing.fuzz({}, struct {
        fn testOne(_: void, smith: *std.testing.Smith) !void {
            const input = smith.in orelse return;
            var tok = Tokenizer.init(input);
            // Consume all tokens until EOF
            while (true) {
                const token = tok.next();
                if (token == .eof) break;
            }
        }
    }.testOne, .{
        .corpus = &.{
            "data_1ABC",
            "loop_\n_atom_site.id\n_atom_site.type_symbol\n1 C\n2 N",
            "'hello world'",
            "\"test value\"",
            ";first line\nsecond line\n;",
            "# comment\ndata_TEST",
            "DATA_test LOOP_",
            "'it''s ok'",
        },
    });
}

/// Tokenize `source` with `next` alone and with plain values read ahead,
/// `batch` at a time, and expect the same tokens and positions.
fn expectPlainValuesAgree(source: []const u8, batch: usize) !void {
    var reference = Tokenizer.init(source);
    var fast = Tokenizer.init(source);
    var buffer: [7][]const u8 = undefined;
    while (true) {
        const n = fast.nextPlainValues(buffer[0..batch]);
        for (buffer[0..n]) |value| {
            const expected = reference.next();
            try std.testing.expectEqual(Token.value, std.meta.activeTag(expected));
            try std.testing.expectEqual(expected.value.ptr, value.ptr);
            try std.testing.expectEqual(expected.value.len, value.len);
        }
        if (n == batch) continue;

        // The read-ahead stopped: both read the next token with `next`
        const expected = reference.next();
        const actual = fast.next();
        try std.testing.expectEqual(std.meta.activeTag(expected), std.meta.activeTag(actual));
        if (expected.getString()) |text| {
            try std.testing.expectEqual(text.ptr, actual.getString().?.ptr);
            try std.testing.expectEqual(text.len, actual.getString().?.len);
        }
        try std.testing.expectEqual(reference.pos, fast.pos);
        try std.testing.expectEqual(reference.line, fast.line);
        try std.testing.expectEqual(reference.col, fast.col);
        if (expected == .eof or expected == .err) break;
    }
}

/// `text` `n` times.
fn repeat(comptime text: []const u8, comptime n: usize) *const [text.len * n]u8 {
    return comptime blk: {
        var out: [text.len * n]u8 = undefined;
        for (0..n) |i| @memcpy(out[i * text.len ..][0..text.len], text);
        const final = out;
        break :blk &final;
    };
}

/// Tokenize `source` with plain values read one at a time and skipped in
/// runs, and expect the same counts, tokens and positions.
fn expectSkipAgrees(source: []const u8) !void {
    var reference = Tokenizer.init(source);
    var fast = Tokenizer.init(source);
    while (true) {
        var n_expected: usize = 0;
        while (reference.nextPlainValue() != null) n_expected += 1;
        try std.testing.expectEqual(n_expected, fast.skipPlainValues());

        const expected = reference.next();
        const actual = fast.next();
        try std.testing.expectEqual(std.meta.activeTag(expected), std.meta.activeTag(actual));
        if (expected.getString()) |text| {
            try std.testing.expectEqual(text.ptr, actual.getString().?.ptr);
            try std.testing.expectEqual(text.len, actual.getString().?.len);
        }
        try std.testing.expectEqual(reference.pos, fast.pos);
        try std.testing.expectEqual(reference.line, fast.line);
        try std.testing.expectEqual(reference.col, fast.col);
        if (expected == .eof or expected == .err) break;
    }
}

test "plain values read ahead are the tokens of next" {
    const long_value = repeat("x", 150);
    const sources = [_][]const u8{
        "",
        " ",
        "\n\n\n",
        "1 2 3",
        repeat("ATOM 1 N N . MET A 1 1 ? -21.198 -17.062 3.056 1.00 50.12 ? 1 MET A N 1\n", 9),
        repeat("ATOM   1   N  N   . SER A 1 1  ? 1.0 2.0 3.0\r\nATOM\t2 C 'C A' . LEU B 1 2 ? 4.0 5.0 6.0\r\n", 5),
        // Keywords, and values that only start like them
        "data_X loop_ _a.b 1 2 save_f save_ stop_ SER LEU ASP data loop save dat_ da_a_ LOOP_ DATA_y sav",
        "S\nL\nD\n_tag v\nSD1__ x\nabcd_ 1\nlo_p_ 2\nlxxx_yy 3",
        // Text blocks: a semicolon starts one only in the first column
        "a ;b c\n;text block\nmore\n;\nd ;e\n; another\n;\n;x\n;",
        "1 2\n;unterminated",
        // Quoted strings and comments
        "'a b' \"c d\" e'f g\"h # comment 1 2\ni #j\n#k\n l",
        "'unterminated 1 2 3",
        "a#b c#d\n# full line\n e",
        // Values and gaps longer than a block
        long_value ++ " 1 " ++ long_value ++ "\n" ++ long_value,
        "1" ++ repeat(" ", 200) ++ "2\n" ++ repeat("\n", 130) ++ "3 " ++ long_value ++ " _t 4",
        repeat(" ", 63) ++ "ab " ++ repeat(" ", 61) ++ "cd" ++ repeat(" ", 64) ++ ";e\n" ++ repeat(" ", 63) ++ "\n;f\n;\n" ++ repeat("9 ", 80),
        repeat("v ", 31) ++ "data_z " ++ repeat("w ", 40) ++ "\n;t\n;\n" ++ repeat("u ", 70) ++ "'q' " ++ repeat("p ", 70),
        // Tokens that start right after a keyword or the end of a text block
        "loop_abc 1 2 loop_'q' loop_;x " ++ repeat("7 ", 60) ++ "loop_def " ++ repeat("8 ", 60),
        ";t\n;abc d\n;u\n;'v w' " ++ repeat("x ", 70) ++ "\n;y\n;z1 " ++ repeat("x ", 70),
        // Other control characters are not whitespace
        "a\x0bb c\x0cd \x00 e\x1ff " ++ repeat("g ", 40),
    };
    for (sources) |source| {
        for (1..8) |batch| try expectPlainValuesAgree(source, batch);
        try expectSkipAgrees(source);
    }

    // Every way a block can be cut: the same rows after 0 to 70 blanks
    const rows = repeat("ATOM 12 CA C . SER A 1 3 ? 1.5 -2.5 3.25\n;text\n;\nLEU 'q r' dx 7 loop_ _x.y 1\n", 4);
    var padded: [70 + rows.len]u8 = undefined;
    for (0..71) |lead| {
        @memset(padded[0..lead], ' ');
        @memcpy(padded[lead..][0..rows.len], rows);
        try expectPlainValuesAgree(padded[0 .. lead + rows.len], 5);
        try expectSkipAgrees(padded[0 .. lead + rows.len]);
    }

    // Random sources over the bytes that matter
    var prng = std.Random.DefaultPrng.init(11);
    const alphabet = "    \n\n\t\r;'\"#_dlsSD_ax19.-?";
    var random_source: [400]u8 = undefined;
    for (0..3000) |_| {
        const len = prng.random().uintLessThan(usize, random_source.len + 1);
        for (random_source[0..len]) |*c| c.* = alphabet[prng.random().uintLessThan(usize, alphabet.len)];
        try expectPlainValuesAgree(random_source[0..len], 1 + prng.random().uintLessThan(usize, 7));
        try expectSkipAgrees(random_source[0..len]);
    }
}
