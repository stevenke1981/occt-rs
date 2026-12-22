//! Whitespace tokenizer with bounds on every declared count.

use occt_core::{KernelError, KernelResult};

pub(super) fn bad(detail: impl Into<String>) -> KernelError {
    KernelError::IoFormatError {
        format: "BREP",
        detail: detail.into(),
    }
}

pub(super) fn unsupported(detail: impl Into<String>) -> KernelError {
    KernelError::UnsupportedOperation {
        detail: format!("BREP: {}", detail.into()),
    }
}

pub(super) struct Lexer<'a> {
    rest: &'a str,
}

impl<'a> Lexer<'a> {
    pub fn new(input: &'a str) -> Self {
        Self { rest: input }
    }

    pub fn peek(&self) -> Option<&'a str> {
        let t = self.rest.trim_ascii_start();
        let end = t.find(|c: char| c.is_ascii_whitespace()).unwrap_or(t.len());
        (end > 0).then(|| &t[..end])
    }

    pub fn token(&mut self) -> KernelResult<&'a str> {
        let t = self.rest.trim_ascii_start();
        let end = t.find(|c: char| c.is_ascii_whitespace()).unwrap_or(t.len());
        if end == 0 {
            return Err(bad("unexpected end of input"));
        }
        self.rest = &t[end..];
        Ok(&t[..end])
    }

    pub fn expect(&mut self, word: &str) -> KernelResult<()> {
        let t = self.token()?;
        if t == word {
            Ok(())
        } else {
            Err(bad(format!("expected '{word}', found '{}'", clip(t))))
        }
    }

    pub fn real(&mut self) -> KernelResult<f64> {
        let t = self.token()?;
        t.parse::<f64>()
            .ok()
            .filter(|v| v.is_finite())
            .ok_or_else(|| bad(format!("expected a finite number, found '{}'", clip(t))))
    }

    pub fn reals<const N: usize>(&mut self) -> KernelResult<[f64; N]> {
        let mut out = [0.0; N];
        for v in &mut out {
            *v = self.real()?;
        }
        Ok(out)
    }

    pub fn int(&mut self) -> KernelResult<i64> {
        let t = self.token()?;
        t.parse::<i64>()
            .map_err(|_| bad(format!("expected an integer, found '{}'", clip(t))))
    }

    /// Non-negative index or small enumeration value.
    pub fn index(&mut self) -> KernelResult<usize> {
        usize::try_from(self.int()?).map_err(|_| bad("negative index"))
    }

    pub fn flag(&mut self) -> KernelResult<bool> {
        match self.token()? {
            "0" => Ok(false),
            "1" => Ok(true),
            t => Err(bad(format!("expected 0 or 1, found '{}'", clip(t)))),
        }
    }

    /// A declared element count, rejected when the remaining input cannot hold
    /// `tokens` tokens for each element.
    pub fn count(&mut self, tokens: usize) -> KernelResult<usize> {
        let n = self.index()?;
        self.check_count(n, tokens)
    }

    pub fn check_count(&self, n: usize, tokens: usize) -> KernelResult<usize> {
        if n.saturating_mul(tokens.max(1)) > self.rest.len() / 2 + 1 {
            return Err(bad(format!("declared count {n} exceeds the input size")));
        }
        Ok(n)
    }

    pub fn skip(&mut self, n: usize) -> KernelResult<()> {
        for _ in 0..n {
            self.token()?;
        }
        Ok(())
    }

    /// `3CN`: an index with the continuity name glued to it.
    pub fn index_with_suffix(&mut self) -> KernelResult<usize> {
        let t = self.token()?;
        let end = t.find(|c: char| !c.is_ascii_digit()).unwrap_or(t.len());
        let value = t[..end]
            .parse()
            .map_err(|_| bad(format!("expected an index, found '{}'", clip(t))))?;
        if end == t.len() {
            self.token()?;
        }
        Ok(value)
    }

    pub fn section(&mut self, name: &str, tokens: usize) -> KernelResult<usize> {
        self.expect(name)?;
        self.count(tokens)
    }
}

fn clip(t: &str) -> String {
    t.chars().take(32).collect()
}
