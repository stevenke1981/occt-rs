//! IGES fixed-format records: global section, directory entries and parameter data.

use occt_core::{KernelError, KernelResult};

/// Columns of one record; trailing blanks may have been trimmed by a transfer.
const RECORD: usize = 80;

/// One directory entry with its tokenised parameter record.
#[derive(Debug)]
pub(crate) struct Entry {
    pub etype: u32,
    pub form: i64,
    /// Directory entry sequence number (odd).
    pub de: usize,
    /// Directory entry of the transformation matrix, or 0.
    pub matrix: usize,
    /// Subordinate entity switch: 1 and 3 mean physically dependent.
    pub subordinate: u8,
    /// Parameters; index 0 repeats the entity type.
    pub fields: Vec<String>,
}

#[derive(Debug)]
pub(crate) struct Model {
    pub entries: Vec<Entry>,
    /// Millimetres per model unit.
    pub unit_mm: f64,
    /// Model space scale of the global section (informative).
    pub scale: f64,
    /// Minimum resolution in model units, 0 when unspecified.
    pub resolution: f64,
}

pub(crate) fn bad(detail: impl Into<String>) -> KernelError {
    KernelError::IoFormatError {
        format: "IGES",
        detail: detail.into(),
    }
}

impl Entry {
    pub fn error(&self, detail: impl std::fmt::Display) -> KernelError {
        bad(format!(
            "entity type {} (DE {}): {detail}",
            self.etype, self.de
        ))
    }

    pub fn unsupported(&self, detail: &str) -> KernelError {
        KernelError::UnsupportedOperation {
            detail: format!(
                "IGES entity type {} form {} (DE {}): {detail}",
                self.etype, self.form, self.de
            ),
        }
    }

    fn field(&self, i: usize) -> &str {
        self.fields.get(i).map_or("", String::as_str)
    }

    /// A defaulted (empty or missing) real is zero.
    pub fn real(&self, i: usize) -> KernelResult<f64> {
        parse_real(self.field(i))
            .ok_or_else(|| self.error(format_args!("invalid number in parameter {i}")))
    }

    pub fn point(&self, i: usize) -> KernelResult<occt_math::Point3> {
        Ok(occt_math::Point3::new(
            self.real(i)?,
            self.real(i + 1)?,
            self.real(i + 2)?,
        ))
    }

    pub fn int(&self, i: usize) -> KernelResult<i64> {
        parse_int(self.field(i))
            .ok_or_else(|| self.error(format_args!("invalid integer in parameter {i}")))
    }

    /// A directory entry pointer; 0 when defaulted.
    pub fn pointer(&self, i: usize) -> KernelResult<usize> {
        usize::try_from(self.int(i)?.unsigned_abs())
            .map_err(|_| self.error(format_args!("invalid pointer in parameter {i}")))
    }

    /// A count of items of `width` parameters each that must follow parameter `i`.
    /// Rejecting impossible counts here bounds every later allocation.
    pub fn count(&self, i: usize, width: usize) -> KernelResult<usize> {
        let n = usize::try_from(self.int(i)?)
            .map_err(|_| self.error(format_args!("negative count in parameter {i}")))?;
        self.fits(n, width, i + 1)?;
        Ok(n)
    }

    /// Checks that `n` items of `width` parameters starting at `from` exist.
    pub fn fits(&self, n: usize, width: usize, from: usize) -> KernelResult<()> {
        let available = self.fields.len().saturating_sub(from);
        if n.checked_mul(width).is_none_or(|need| need > available) {
            return Err(self.error(format_args!("truncated: {n} items do not fit")));
        }
        Ok(())
    }

    pub fn reals(&self, from: usize, n: usize) -> KernelResult<Vec<f64>> {
        self.fits(n, 1, from)?;
        (from..from + n).map(|i| self.real(i)).collect()
    }
}

fn parse_real(s: &str) -> Option<f64> {
    if s.is_empty() {
        return Some(0.0);
    }
    let value: f64 = if s.contains(['D', 'd']) {
        s.replace(['D', 'd'], "E").parse().ok()?
    } else {
        s.parse().ok()?
    };
    // Coordinates this large overflow in products and are never meaningful.
    (value.is_finite() && value.abs() <= 1e18).then_some(value)
}

fn parse_int(s: &str) -> Option<i64> {
    if s.is_empty() {
        return Some(0);
    }
    s.parse().ok()
}

/// Splits one record at `delimiter` up to `terminator`, keeping Hollerith text whole.
fn tokenise(data: &[u8], delimiter: u8, terminator: u8) -> KernelResult<Vec<String>> {
    let mut fields = Vec::new();
    let mut at = 0;
    loop {
        while at < data.len() && data[at] == b' ' {
            at += 1;
        }
        let start = at;
        while at < data.len() && data[at].is_ascii_digit() {
            at += 1;
        }
        if at > start && data.get(at) == Some(&b'H') {
            let length: usize = ascii(&data[start..at])
                .parse()
                .map_err(|_| bad("oversized Hollerith string"))?;
            let text = data
                .get(at + 1..)
                .and_then(|rest| rest.get(..length))
                .ok_or_else(|| bad("Hollerith string runs past its record"))?;
            fields.push(ascii(text));
            at += 1 + length;
            while at < data.len() && data[at] == b' ' {
                at += 1;
            }
        } else {
            at = start;
            while at < data.len() && data[at] != delimiter && data[at] != terminator {
                at += 1;
            }
            fields.push(ascii(&data[start..at]).trim().to_owned());
        }
        match data.get(at) {
            Some(&c) if c == delimiter => at += 1,
            Some(&c) if c == terminator => return Ok(fields),
            Some(_) => return Err(bad("missing delimiter after a Hollerith string")),
            None => return Err(bad("record without a record delimiter")),
        }
    }
}

fn ascii(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

/// Reads the two delimiters that open the global section.
fn delimiters(global: &[u8]) -> KernelResult<(u8, u8)> {
    let custom = |at: usize| -> Option<u8> {
        (global.get(at..at + 2) == Some(b"1H")).then(|| global.get(at + 2).copied())?
    };
    let (delimiter, mut at) = match custom(0) {
        Some(c) => (c, 3),
        None => (b',', 0),
    };
    if global.get(at) != Some(&delimiter) {
        return Err(bad("global section does not start with its delimiters"));
    }
    at += 1;
    let terminator = custom(at).unwrap_or(b';');
    let reserved = |c: u8| c.is_ascii_digit() || b" +-.DEH".contains(&c) || !c.is_ascii_graphic();
    if reserved(delimiter) || reserved(terminator) || delimiter == terminator {
        return Err(bad("invalid parameter or record delimiter"));
    }
    Ok((delimiter, terminator))
}

struct Global {
    delimiter: u8,
    terminator: u8,
    unit_mm: f64,
    scale: f64,
    resolution: f64,
}

fn unit_by_name(name: &str) -> Option<f64> {
    Some(match name.trim().to_ascii_uppercase().as_str() {
        "IN" | "INCH" => 25.4,
        "MM" => 1.0,
        "FT" => 304.8,
        "MI" => 1_609_344.0,
        "M" => 1000.0,
        "KM" => 1e6,
        "MIL" => 0.0254,
        "UM" => 1e-3,
        "CM" => 10.0,
        "UIN" => 2.54e-5,
        _ => return None,
    })
}

fn global_section(text: &[u8]) -> KernelResult<Global> {
    if text.is_empty() {
        return Ok(Global {
            delimiter: b',',
            terminator: b';',
            unit_mm: 1.0,
            scale: 1.0,
            resolution: 0.0,
        });
    }
    let (delimiter, terminator) = delimiters(text)?;
    // Skip the two delimiter parameters: they contain the delimiters themselves.
    let skip = if text.starts_with(b"1H") { 4 } else { 1 };
    let custom_end = text.get(skip..skip + 2) == Some(b"1H");
    let rest = skip + if custom_end { 4 } else { 1 };
    let fields = tokenise(text.get(rest..).unwrap_or_default(), delimiter, terminator)?;
    // `fields[0]` is global parameter 3.
    let field = |n: usize| fields.get(n - 3).map_or("", String::as_str);
    let number =
        |n: usize| parse_real(field(n)).ok_or_else(|| bad(format!("invalid global parameter {n}")));
    let name = field(15);
    let flag = parse_int(field(14)).ok_or_else(|| bad("invalid unit flag"))?;
    let unit_mm = match flag {
        1 => 25.4,
        2 => 1.0,
        4 => 304.8,
        5 => 1_609_344.0,
        6 => 1000.0,
        7 => 1e6,
        8 => 0.0254,
        9 => 1e-3,
        10 => 10.0,
        11 => 2.54e-5,
        // A defaulted flag means inches unless a unit name says otherwise.
        0 | 3 if name.is_empty() => 25.4,
        0 | 3 => unit_by_name(name).ok_or_else(|| bad(format!("unknown unit '{name}'")))?,
        other => return Err(bad(format!("unknown unit flag {other}"))),
    };
    let scale = number(13)?;
    let resolution = number(19)?.abs();
    Ok(Global {
        delimiter,
        terminator,
        unit_mm,
        scale: if scale > 0.0 { scale } else { 1.0 },
        resolution,
    })
}

/// Columns `from..to` of a directory line as an integer; blank means zero.
fn column(line: &[u8; RECORD], index: usize) -> KernelResult<i64> {
    let text = ascii(&line[index * 8..index * 8 + 8]);
    parse_int(text.trim()).ok_or_else(|| bad(format!("invalid directory field '{}'", text.trim())))
}

/// Parses the whole file. Every directory entry owns its parameter lines, so the
/// total work is linear in the file size.
pub(crate) fn parse(source: &str) -> KernelResult<Model> {
    let mut global = Vec::new();
    let mut directory = Vec::new();
    let mut data: Vec<[u8; 64]> = Vec::new();
    let mut terminated = false;
    for (number, raw) in source.lines().enumerate() {
        let bytes = raw.trim_end_matches('\r').as_bytes();
        if terminated {
            if bytes.iter().all(|&b| b == b' ' || b == 0x1a) {
                continue;
            }
            return Err(bad("data after the terminate section"));
        }
        if bytes.len() < 73 || bytes.len() > RECORD || !bytes.is_ascii() {
            return Err(bad(format!(
                "line {} is not an 80 column ASCII record",
                number + 1
            )));
        }
        let mut line = [b' '; RECORD];
        line[..bytes.len()].copy_from_slice(bytes);
        match line[72] {
            b'S' => {}
            b'G' => global.extend_from_slice(&line[..72]),
            b'D' => directory.push(line),
            b'P' => {
                let mut head = [b' '; 64];
                head.copy_from_slice(&line[..64]);
                data.push(head);
            }
            b'T' => terminated = true,
            other => {
                return Err(bad(format!(
                    "unknown section '{}' (compressed and binary IGES are not supported)",
                    char::from(other)
                )));
            }
        }
    }
    if !terminated {
        return Err(bad("missing terminate (T) section"));
    }
    if directory.len() % 2 != 0 {
        return Err(bad("directory section has an odd line count"));
    }
    let settings = global_section(&global)?;
    let mut entries = Vec::with_capacity(directory.len() / 2);
    let mut consumed = 0usize;
    for (index, pair) in directory.chunks_exact(2).enumerate() {
        let etype = u32::try_from(column(&pair[0], 0)?).map_err(|_| bad("invalid entity type"))?;
        let start = usize::try_from(column(&pair[0], 1)?).unwrap_or(0);
        let count = usize::try_from(column(&pair[1], 3)?).unwrap_or(usize::MAX);
        let de = 2 * index + 1;
        let fail = |what: &str| bad(format!("entity type {etype} (DE {de}): {what}"));
        consumed = consumed.saturating_add(count);
        if consumed > data.len() {
            return Err(fail("parameter lines overlap or run past the section"));
        }
        let fields = if etype == 0 {
            Vec::new()
        } else {
            let lines = start
                .checked_sub(1)
                .and_then(|first| data.get(first..first.checked_add(count)?))
                .ok_or_else(|| fail("parameter pointer out of bounds"))?;
            let joined: Vec<u8> = lines.iter().flatten().copied().collect();
            let fields = tokenise(&joined, settings.delimiter, settings.terminator)
                .map_err(|_| fail("malformed parameter record"))?;
            if fields.first().and_then(|f| f.parse::<u32>().ok()) != Some(etype) {
                return Err(fail("parameter record does not match the entity type"));
            }
            fields
        };
        let status = &pair[0][64..72];
        let subordinate = ascii(&status[2..4]).trim().parse().unwrap_or(0);
        entries.push(Entry {
            etype,
            form: column(&pair[1], 4)?,
            de,
            matrix: usize::try_from(column(&pair[0], 6)?).unwrap_or(0),
            subordinate,
            fields,
        });
    }
    Ok(Model {
        entries,
        unit_mm: settings.unit_mm,
        scale: settings.scale,
        resolution: settings.resolution,
    })
}

impl Model {
    /// The entry a directory pointer refers to.
    pub fn entry(&self, pointer: usize) -> KernelResult<&Entry> {
        (pointer % 2 == 1)
            .then(|| self.entries.get(pointer / 2))
            .flatten()
            .ok_or_else(|| bad(format!("dangling directory pointer {pointer}")))
    }
}
