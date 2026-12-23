//! Parser for the request files of Forma 3D, with limits on size, nesting and
//! value count. Results are written with [`crate::exchange::json::Json`].

use super::Refusal;

/// Largest request: several shapes of at most 64 MiB each.
pub const MAX_BYTES: u64 = 256 * 1024 * 1024;
/// Deepest nesting of arrays and objects.
pub const MAX_DEPTH: usize = 32;
/// Largest number of values in one request.
pub const MAX_VALUES: usize = 4_000_000;

#[derive(Debug, Clone, PartialEq)]
pub enum Value {
    Null,
    Bool(bool),
    Num(f64),
    Str(String),
    Arr(Vec<Value>),
    Obj(Vec<(String, Value)>),
}

fn bad(what: &str) -> Refusal {
    Refusal::new(format!("請求格式無效：{what}"))
}

impl Value {
    /// The member `key` of an object; the last one wins, as in Python.
    #[must_use]
    pub fn get(&self, key: &str) -> Option<&Value> {
        match self {
            Self::Obj(fields) => fields.iter().rev().find(|f| f.0 == key).map(|f| &f.1),
            _ => None,
        }
    }

    pub fn field(&self, key: &str) -> Result<&Value, Refusal> {
        self.get(key).ok_or_else(|| bad(&format!("缺少 {key}")))
    }

    pub fn num(&self) -> Result<f64, Refusal> {
        match self {
            Self::Num(x) => Ok(*x),
            Self::Bool(b) => Ok(f64::from(u8::from(*b))),
            _ => Err(bad("需要數值")),
        }
    }

    pub fn str(&self) -> Result<&str, Refusal> {
        match self {
            Self::Str(s) => Ok(s),
            _ => Err(bad("需要字串")),
        }
    }

    pub fn arr(&self) -> Result<&[Value], Refusal> {
        match self {
            Self::Arr(items) => Ok(items),
            _ => Err(bad("需要陣列")),
        }
    }

    /// Python truth of a value: empty, zero and null are false.
    #[must_use]
    pub fn truthy(&self) -> bool {
        match self {
            Self::Null => false,
            Self::Bool(b) => *b,
            Self::Num(x) => *x != 0.0,
            Self::Str(s) => !s.is_empty(),
            Self::Arr(a) => !a.is_empty(),
            Self::Obj(o) => !o.is_empty(),
        }
    }

    pub fn nums(&self) -> Result<Vec<f64>, Refusal> {
        self.arr()?.iter().map(Value::num).collect()
    }

    /// An array of exactly `N` numbers.
    pub fn tuple<const N: usize>(&self) -> Result<[f64; N], Refusal> {
        let items = self.arr()?;
        if items.len() != N {
            return Err(bad(&format!("需要 {N} 個數值")));
        }
        let mut out = [0.0; N];
        for (slot, item) in out.iter_mut().zip(items) {
            *slot = item.num()?;
        }
        Ok(out)
    }
}

struct Parser<'a> {
    text: &'a str,
    at: usize,
    values: usize,
}

impl Parser<'_> {
    fn peek(&self) -> Option<u8> {
        self.text.as_bytes().get(self.at).copied()
    }

    fn space(&mut self) {
        while matches!(self.peek(), Some(b' ' | b'\t' | b'\n' | b'\r')) {
            self.at += 1;
        }
    }

    fn eat(&mut self, byte: u8) -> bool {
        self.space();
        let found = self.peek() == Some(byte);
        if found {
            self.at += 1;
        }
        found
    }

    fn word(&mut self, word: &str, value: Value) -> Result<Value, Refusal> {
        if self.text[self.at..].starts_with(word) {
            self.at += word.len();
            Ok(value)
        } else {
            Err(bad("無法辨識的值"))
        }
    }

    fn hex(&mut self) -> Result<u32, Refusal> {
        let digits = self
            .text
            .get(self.at..self.at + 4)
            .filter(|d| d.bytes().all(|b| b.is_ascii_hexdigit()))
            .ok_or_else(|| bad("\\u 跳脫不完整"))?;
        self.at += 4;
        u32::from_str_radix(digits, 16).map_err(|_| bad("\\u 跳脫無效"))
    }

    fn escape(&mut self) -> Result<char, Refusal> {
        let c = self.peek().ok_or_else(|| bad("字串未結束"))?;
        self.at += 1;
        Ok(match c {
            b'"' => '"',
            b'\\' => '\\',
            b'/' => '/',
            b'b' => '\u{8}',
            b'f' => '\u{c}',
            b'n' => '\n',
            b'r' => '\r',
            b't' => '\t',
            b'u' => {
                let mut code = self.hex()?;
                if (0xD800..0xDC00).contains(&code) && self.text[self.at..].starts_with("\\u") {
                    self.at += 2;
                    let low = self.hex()?;
                    if !(0xDC00..0xE000).contains(&low) {
                        return Err(bad("代理對無效"));
                    }
                    code = 0x10000 + ((code - 0xD800) << 10) + (low - 0xDC00);
                }
                char::from_u32(code).ok_or_else(|| bad("代理對無效"))?
            }
            _ => return Err(bad("未知的跳脫字元")),
        })
    }

    /// The text of a string whose opening quote has been read.
    fn string(&mut self) -> Result<String, Refusal> {
        let mut out = String::new();
        loop {
            let rest = &self.text.as_bytes()[self.at..];
            let stop = rest
                .iter()
                .position(|&b| b == b'"' || b == b'\\' || b < 0x20)
                .ok_or_else(|| bad("字串未結束"))?;
            out.push_str(&self.text[self.at..self.at + stop]);
            self.at += stop + 1;
            match rest[stop] {
                b'"' => return Ok(out),
                b'\\' => out.push(self.escape()?),
                _ => return Err(bad("字串含控制字元")),
            }
        }
    }

    fn number(&mut self) -> Result<Value, Refusal> {
        let start = self.at;
        while matches!(
            self.peek(),
            Some(b'0'..=b'9' | b'-' | b'+' | b'.' | b'e' | b'E')
        ) {
            self.at += 1;
        }
        self.text[start..self.at]
            .parse::<f64>()
            .ok()
            .filter(|x| x.is_finite())
            .map(Value::Num)
            .ok_or_else(|| bad("數值無效"))
    }

    fn value(&mut self, depth: usize) -> Result<Value, Refusal> {
        self.values += 1;
        if self.values > MAX_VALUES {
            return Err(bad("值的數量過多"));
        }
        self.space();
        match self.peek() {
            Some(open @ (b'[' | b'{')) => {
                if depth >= MAX_DEPTH {
                    return Err(bad("巢狀層數過深"));
                }
                self.at += 1;
                if open == b'[' {
                    self.array(depth + 1)
                } else {
                    self.object(depth + 1)
                }
            }
            Some(b'"') => {
                self.at += 1;
                self.string().map(Value::Str)
            }
            Some(b't') => self.word("true", Value::Bool(true)),
            Some(b'f') => self.word("false", Value::Bool(false)),
            Some(b'n') => self.word("null", Value::Null),
            Some(b'-' | b'0'..=b'9') => self.number(),
            _ => Err(bad("無法辨識的值")),
        }
    }

    fn array(&mut self, depth: usize) -> Result<Value, Refusal> {
        let mut out = Vec::new();
        if self.eat(b']') {
            return Ok(Value::Arr(out));
        }
        loop {
            out.push(self.value(depth)?);
            if self.eat(b']') {
                return Ok(Value::Arr(out));
            }
            if !self.eat(b',') {
                return Err(bad("陣列缺少逗號"));
            }
        }
    }

    fn object(&mut self, depth: usize) -> Result<Value, Refusal> {
        let mut out = Vec::new();
        if self.eat(b'}') {
            return Ok(Value::Obj(out));
        }
        loop {
            if !self.eat(b'"') {
                return Err(bad("物件鍵需為字串"));
            }
            let key = self.string()?;
            if !self.eat(b':') {
                return Err(bad("物件缺少冒號"));
            }
            out.push((key, self.value(depth)?));
            if self.eat(b'}') {
                return Ok(Value::Obj(out));
            }
            if !self.eat(b',') {
                return Err(bad("物件缺少逗號"));
            }
        }
    }
}

/// Parses one JSON document.
pub fn parse(data: &[u8]) -> Result<Value, Refusal> {
    if data.len() as u64 > MAX_BYTES {
        return Err(bad("超過 256 MiB"));
    }
    let text = std::str::from_utf8(data).map_err(|_| bad("不是 UTF-8"))?;
    let mut parser = Parser {
        text,
        at: 0,
        values: 0,
    };
    let value = parser.value(0)?;
    parser.space();
    if parser.at != text.len() {
        return Err(bad("結尾有多餘內容"));
    }
    Ok(value)
}
