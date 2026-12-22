//! Strict ISO 10303-21 exchange-structure reader used by the B-Rep importer.
//! Comments, line breaks, complex instances and several `DATA` sections are accepted;
//! anything structurally broken is an error rather than a silently dropped entity.

use crate::step::{StepDocument, StepEntity};
use crate::step_units::invalid;
use occt_core::KernelResult;

/// Parses a physical file into entities. Strings keep their STEP escapes.
pub(crate) fn parse_exchange(input: &str) -> KernelResult<StepDocument> {
    let mut doc = StepDocument {
        header_description: String::new(),
        header_name: String::new(),
        file_schema: String::new(),
        entities: Vec::new(),
    };
    let mut section = Section::Outside;
    let (mut opened, mut closed) = (false, false);
    for statement in statements(input.trim_start_matches('\u{feff}'))? {
        let s = statement.trim();
        if closed {
            return Err(invalid("data after END-ISO-10303-21"));
        }
        if !opened {
            if s != "ISO-10303-21" {
                return Err(invalid("missing ISO-10303-21; header"));
            }
            opened = true;
            continue;
        }
        match s {
            "END-ISO-10303-21" if section == Section::Outside => closed = true,
            "ENDSEC" if section != Section::Outside => section = Section::Outside,
            "HEADER" if section == Section::Outside => section = Section::Header,
            "ANCHOR" | "REFERENCE" | "SIGNATURE" if section == Section::Outside => {
                section = Section::Other;
            }
            _ if section == Section::Outside && is_data_keyword(s) => section = Section::Data,
            _ => match section {
                Section::Data => doc.entities.push(instance(s)?),
                Section::Header if s.starts_with("FILE_DESCRIPTION") => {
                    doc.header_description = s.to_owned();
                }
                Section::Header if s.starts_with("FILE_NAME") => doc.header_name = s.to_owned(),
                Section::Header if s.starts_with("FILE_SCHEMA") => doc.file_schema = s.to_owned(),
                Section::Header | Section::Other => {}
                Section::Outside => {
                    return Err(invalid("statement outside a STEP section"));
                }
            },
        }
    }
    if !closed {
        return Err(invalid("missing END-ISO-10303-21; footer (truncated file)"));
    }
    Ok(doc)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Section {
    Outside,
    Header,
    Data,
    Other,
}

fn is_data_keyword(s: &str) -> bool {
    s.strip_prefix("DATA")
        .is_some_and(|rest| rest.trim_start().is_empty() || rest.trim_start().starts_with('('))
}

/// Splits at `;` outside strings and comments, checking that parentheses balance.
fn statements(text: &str) -> KernelResult<Vec<String>> {
    let mut out = Vec::new();
    let mut current = String::new();
    let mut quoted = false;
    let mut depth = 0usize;
    let mut chars = text.chars().peekable();
    while let Some(c) = chars.next() {
        if quoted {
            match c {
                '\'' => quoted = false,
                '\r' | '\n' => continue,
                _ => {}
            }
            current.push(c);
            continue;
        }
        match c {
            '/' if chars.peek() == Some(&'*') => {
                chars.next();
                let mut star = false;
                loop {
                    let Some(next) = chars.next() else {
                        return Err(invalid("unterminated comment"));
                    };
                    if star && next == '/' {
                        break;
                    }
                    star = next == '*';
                }
                current.push(' ');
                continue;
            }
            '\'' => quoted = true,
            '(' => depth += 1,
            ')' => {
                depth = depth
                    .checked_sub(1)
                    .ok_or_else(|| invalid("unbalanced parenthesis"))?;
            }
            ';' => {
                if depth != 0 {
                    return Err(invalid("unbalanced parenthesis"));
                }
                out.push(std::mem::take(&mut current));
                continue;
            }
            '\r' | '\n' | '\t' => {
                current.push(' ');
                continue;
            }
            _ => {}
        }
        current.push(c);
    }
    if quoted || !current.trim().is_empty() {
        return Err(invalid("truncated STEP statement or string"));
    }
    Ok(out)
}

fn instance(s: &str) -> KernelResult<StepEntity> {
    let bad = || {
        let head: String = s.chars().take(40).collect();
        invalid(format!("malformed entity instance '{head}'"))
    };
    let (id, rhs) = s
        .strip_prefix('#')
        .and_then(|rest| rest.split_once('='))
        .ok_or_else(bad)?;
    let id = id.trim().parse::<u64>().map_err(|_| bad())?;
    let rhs = rhs.trim();
    let open = rhs.find('(').ok_or_else(bad)?;
    let body = rhs[open + 1..].strip_suffix(')').ok_or_else(bad)?;
    let name = rhs[..open].trim();
    if !name
        .chars()
        .all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '!')
    {
        return Err(bad());
    }
    Ok(StepEntity {
        id,
        entity_type: name.to_owned(),
        params: body.trim().to_owned(),
    })
}

/// Decodes a quoted STEP string: `''`, `\\`, `\S\`, `\P?\`, `\X\`, `\X2\` and `\X4\`.
/// Sequences that are not valid escapes are kept literally.
pub(crate) fn decode_string(raw: &str) -> String {
    let raw = raw.trim();
    let body = raw
        .strip_prefix('\'')
        .and_then(|s| s.strip_suffix('\''))
        .unwrap_or(raw);
    let body = body.replace("''", "'");
    let mut out = String::with_capacity(body.len());
    let mut rest = body.as_str();
    while let Some(at) = rest.find('\\') {
        out.push_str(&rest[..at]);
        rest = &rest[at..];
        if let Some(used) = escape(rest, &mut out) {
            rest = &rest[used..];
        } else {
            out.push('\\');
            rest = &rest[1..];
        }
    }
    out.push_str(rest);
    out
}

/// Appends one escape at the start of `s`, returning the bytes consumed.
fn escape(s: &str, out: &mut String) -> Option<usize> {
    if s.starts_with("\\\\") {
        out.push('\\');
        return Some(2);
    }
    if let Some(tail) = s.strip_prefix("\\S\\") {
        let c = tail.chars().next()?;
        if !c.is_ascii() {
            return None;
        }
        out.push(char::from(c as u8 | 0x80));
        return Some(3 + 1);
    }
    let bytes = s.as_bytes();
    if bytes.len() >= 4 && bytes[1] == b'P' && bytes[3] == b'\\' && bytes[2].is_ascii_uppercase() {
        // Alternate ISO 8859 pages: only Latin-1 is mapped, the selector is dropped.
        return Some(4);
    }
    if let Some(tail) = s.strip_prefix("\\X\\") {
        let value = u8::from_str_radix(tail.get(..2)?, 16).ok()?;
        out.push(char::from(value));
        return Some(5);
    }
    let width = if s.starts_with("\\X2\\") {
        4
    } else if s.starts_with("\\X4\\") {
        8
    } else {
        return None;
    };
    let tail = &s[4..];
    let end = tail.find("\\X0\\")?;
    let digits = tail.get(..end)?;
    if !digits.is_ascii() || digits.len() % width != 0 {
        return None;
    }
    let units: Option<Vec<u32>> = digits
        .as_bytes()
        .chunks(width)
        .map(|chunk| u32::from_str_radix(std::str::from_utf8(chunk).ok()?, 16).ok())
        .collect();
    let units = units?;
    if width == 4 {
        let utf16 = units.iter().map(|&u| u as u16);
        out.extend(char::decode_utf16(utf16).map(|c| c.unwrap_or(char::REPLACEMENT_CHARACTER)));
    } else {
        out.extend(
            units
                .iter()
                .map(|&u| char::from_u32(u).unwrap_or(char::REPLACEMENT_CHARACTER)),
        );
    }
    Some(4 + end + 4)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decodes_every_string_escape() {
        assert_eq!(decode_string("'it''s'"), "it's");
        assert_eq!(decode_string(r"'a\\b'"), r"a\b");
        assert_eq!(decode_string(r"'\X\E9t\S\i'"), "été");
        assert_eq!(decode_string(r"'\X2\4E2D6587\X0\!'"), "中文!");
        assert_eq!(decode_string(r"'\X4\0001F600\X0\'"), "\u{1F600}");
        assert_eq!(
            decode_string(r"'C:\temp \X2\41\X0\'"),
            r"C:\temp \X2\41\X0\"
        );
    }

    #[test]
    fn accepts_comments_wrapped_and_complex_instances() {
        let doc = parse_exchange(
            "ISO-10303-21;\nHEADER;\nENDSEC;\nDATA;\n/* a; (b */\n#1=CARTESIAN_POINT('x;)',\n\
             (0.,\n1.,2.));\n#2=(A() B($,*));\nENDSEC;\nEND-ISO-10303-21;\n",
        )
        .expect("parse");
        assert_eq!(doc.entities[0].params, "'x;)', (0., 1.,2.)");
        assert_eq!(doc.entities[1].entity_type, "");
        assert_eq!(doc.entities[1].params, "A() B($,*)");
    }

    #[test]
    fn rejects_broken_structure() {
        for text in [
            "",
            "ISO-10303-21;",
            "ISO-10303-21;\nDATA;\n#1=)(;\nENDSEC;\nEND-ISO-10303-21;",
            "ISO-10303-21;\nDATA;\n#1=A('x);\nENDSEC;\nEND-ISO-10303-21;",
            "ISO-10303-21;\nDATA;\n#1=A();\n",
            "ISO-10303-21;\nDATA;\n#x=A();\nENDSEC;\nEND-ISO-10303-21;",
            "ISO-10303-21;\n/* open\nEND-ISO-10303-21;",
        ] {
            assert!(parse_exchange(text).is_err(), "{text}");
        }
    }
}
