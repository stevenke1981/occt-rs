//! A minimal IGES writer for hand-made test files.

/// Entities in file order; each call returns the directory pointer.
pub struct Igs {
    global: String,
    delimiter: char,
    terminator: char,
    /// `(type, form, matrix, dependent, parameters without type and terminator)`.
    entries: Vec<(u32, i32, usize, bool, String)>,
}

impl Igs {
    pub fn new() -> Self {
        Self::with_unit(2)
    }

    /// A file whose global unit flag is `unit`.
    pub fn with_unit(unit: u32) -> Self {
        Self::with_global(
            &format!("1H,,1H;,1Ha,1Ha,1Ha,1Ha,32,38,6,308,15,1Ha,1.,{unit},,1,0.01,1Ha,1E-7;"),
            ',',
            ';',
        )
    }

    pub fn with_global(global: &str, delimiter: char, terminator: char) -> Self {
        Self {
            global: global.to_owned(),
            delimiter,
            terminator,
            entries: Vec::new(),
        }
    }

    fn push(&mut self, entry: (u32, i32, usize, bool, String)) -> usize {
        self.entries.push(entry);
        2 * self.entries.len() - 1
    }

    /// An independent entity.
    pub fn add(&mut self, etype: u32, form: i32, params: impl Into<String>) -> usize {
        self.push((etype, form, 0, false, params.into()))
    }

    /// A physically dependent entity.
    pub fn child(&mut self, etype: u32, form: i32, params: impl Into<String>) -> usize {
        self.push((etype, form, 0, true, params.into()))
    }

    /// Places entity `de` with the transformation matrix entity `matrix`.
    pub fn place(&mut self, de: usize, matrix: usize) {
        self.entries[de / 2].2 = matrix;
    }

    pub fn text(&self) -> String {
        let mut out = format!("{:<72}S{:>7}\n", "test", 1);
        let global: Vec<char> = self.global.chars().collect();
        for (i, chunk) in global.chunks(72).enumerate() {
            let line: String = chunk.iter().collect();
            out.push_str(&format!("{line:<72}G{:>7}\n", i + 1));
        }
        let mut directory = String::new();
        let mut data = String::new();
        let (mut d_line, mut p_line) = (0, 0);
        for (i, (etype, form, matrix, dependent, params)) in self.entries.iter().enumerate() {
            let de = 2 * i + 1;
            let record = format!("{etype}{}{params}{}", self.delimiter, self.terminator);
            let mut lines = vec![String::new()];
            for piece in record.split_inclusive(self.delimiter) {
                if lines.last().is_some_and(|l| l.len() + piece.len() > 64) {
                    lines.push(String::new());
                }
                if let Some(line) = lines.last_mut() {
                    line.push_str(piece);
                }
            }
            let start = p_line + 1;
            for line in &lines {
                p_line += 1;
                data.push_str(&format!("{line:<64}{de:>8}P{p_line:>7}\n"));
            }
            let status = if *dependent { "00010000" } else { "00000000" };
            directory.push_str(&format!(
                "{etype:>8}{start:>8}{0:>8}{0:>8}{0:>8}{0:>8}{matrix:>8}{0:>8}{status}D{1:>7}\n",
                0,
                d_line + 1
            ));
            directory.push_str(&format!(
                "{etype:>8}{0:>8}{0:>8}{1:>8}{form:>8}{2:32}D{3:>7}\n",
                0,
                lines.len(),
                "",
                d_line + 2
            ));
            d_line += 2;
        }
        out.push_str(&directory);
        out.push_str(&data);
        out.push_str(&format!("{:<72}T{:>7}\n", "S      1", 1));
        out
    }
}
