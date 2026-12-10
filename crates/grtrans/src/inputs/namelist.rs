//! List-directed syntax for the rank-one arrays and scalar fields in GRTRANS.
use super::{as_string, Block, Inputs};
use std::collections::HashMap;

#[derive(PartialEq, Debug)]
enum Token {
    Group,
    End,
    Equal,
    Comma,
    Value(String),
}

fn tokens(input: &str) -> Result<Vec<Token>, String> {
    let mut out = Vec::new();
    let mut chars = input.chars().peekable();
    while let Some(ch) = chars.next() {
        match ch {
            '!' => {
                for c in chars.by_ref() {
                    if c == '\n' {
                        break;
                    }
                }
            }
            c if c.is_whitespace() => {}
            '&' | '$' => out.push(Token::Group),
            '/' => out.push(Token::End),
            '=' => out.push(Token::Equal),
            ',' => out.push(Token::Comma),
            _ => {
                let mut word = String::new();
                let mut next = ch;
                loop {
                    word.push(next);
                    if next == '\'' || next == '"' {
                        loop {
                            let c = chars.next().ok_or("unterminated namelist string")?;
                            word.push(c);
                            if c == next {
                                if chars.next_if_eq(&c).is_none() {
                                    break;
                                }
                                word.push(c);
                            }
                        }
                    } else if next == '(' {
                        // Subscripts can contain spaces around the index bounds.
                        for c in chars.by_ref() {
                            if !c.is_whitespace() {
                                word.push(c);
                            }
                            if c == ')' {
                                break;
                            }
                        }
                    }
                    match chars.next_if(|c| !c.is_whitespace() && !",=!/&$".contains(*c)) {
                        Some(c) => next = c,
                        None => break,
                    }
                }
                out.push(Token::Value(word));
            }
        }
    }
    Ok(out)
}

/// Byte bounds in a default-kind Fortran CHARACTER variable.
struct Character<'a> {
    initial: &'a str,
    width: usize,
    start: usize,
    end: usize,
}

impl<'a> Character<'a> {
    fn new(width: usize, initial: &'a str, subscript: Option<&str>) -> Result<Self, String> {
        let mut start = 1;
        let mut end = width;
        if let Some(subscript) = subscript {
            let (lo, hi) = subscript
                .split_once(':')
                .ok_or("character substring requires lower:upper")?;
            if !lo.is_empty() {
                start = lo.parse().map_err(|_| "invalid substring start")?;
            }
            if !hi.is_empty() {
                end = hi.parse().map_err(|_| "invalid substring end")?;
            }
            if start == 0 || end > width || start > end {
                return Err(format!("character substring outside 1:{width}"));
            }
        }
        Ok(Self {
            initial,
            width,
            start: start - 1,
            end,
        })
    }

    fn assign(&self, old: Option<&String>, raw: &str) -> Result<String, String> {
        let prior = old.map(|s| as_string(s));
        let mut bytes = prior.as_deref().unwrap_or(self.initial).as_bytes().to_vec();
        bytes.resize(self.width, b' ');
        let value = as_string(raw);
        let dest = &mut bytes[self.start..self.end];
        dest.fill(b' ');
        let n = dest.len().min(value.len());
        dest[..n].copy_from_slice(&value.as_bytes()[..n]);
        let string = String::from_utf8(bytes).map_err(|_| "substring splits a UTF-8 character")?;
        Ok(format!(
            "'{}'",
            string.trim_end_matches(' ').replace('\'', "''")
        ))
    }
}

struct Target<'a> {
    character: Option<Character<'a>>,
    name: String,
    slot: isize,
    end: isize,
    stride: isize,
}

impl<'a> Target<'a> {
    fn new(
        key: &str,
        character_field: impl FnOnce(&str) -> Option<(usize, &'a str)>,
    ) -> Result<Self, String> {
        let (name, subscript) = match key.split_once('(') {
            None => (key, None),
            Some((name, sub)) => (
                name,
                Some(sub.strip_suffix(')').ok_or("unclosed namelist subscript")?),
            ),
        };
        let name = name.to_ascii_lowercase();
        let len = match name.as_str() {
            "nn" => 3,
            "gridvals" => 4,
            "coefindx" => 7,
            _ => 1,
        };
        let character = character_field(&name)
            .map(|(width, initial)| Character::new(width, initial, subscript))
            .transpose()?;
        let mut target = Self {
            character,
            name,
            slot: 1,
            end: len,
            stride: 1,
        };
        if let Some(s) = subscript.filter(|_| target.character.is_none()) {
            let parts: Vec<_> = s.split(':').collect();
            if parts.len() > 3 {
                return Err("invalid namelist section".into());
            }
            let index = |part: &str, default| {
                if part.is_empty() {
                    Ok(default)
                } else {
                    part.parse::<isize>()
                        .map_err(|_| "invalid namelist subscript")
                }
            };
            target.stride = parts.get(2).map_or(Ok(1), |p| index(p, 1))?;
            if target.stride == 0 {
                return Err("zero namelist stride".into());
            }
            let reverse = target.stride < 0;
            target.slot = index(parts[0], if reverse { len } else { 1 })?;
            target.end = parts
                .get(1)
                .map_or(Ok(len), |p| index(p, if reverse { 1 } else { len }))?;
            if !(1..=len).contains(&target.slot) || !(1..=len).contains(&target.end) {
                return Err(format!("namelist array bound outside {len}"));
            }
        }
        Ok(target)
    }

    fn write(&mut self, block: &mut Block, value: &str) -> Result<(), String> {
        let (count, value) = match value.split_once('*') {
            Some((n, v)) if !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()) => (
                n.parse::<usize>().map_err(|_| "invalid namelist repeat")?,
                v,
            ),
            _ => (1, value),
        };
        if count == 0 {
            return Err("invalid namelist repeat".into());
        }
        for _ in 0..count {
            if (self.stride > 0 && self.slot > self.end)
                || (self.stride < 0 && self.slot < self.end)
            {
                return Err(format!("too many values for {}", self.name));
            }
            if !value.is_empty() {
                let v = block.entry(self.name.clone()).or_default();
                let value = if let Some(character) = &self.character {
                    character.assign(v.first(), value)?
                } else {
                    value.to_owned()
                };
                let i = (self.slot - 1) as usize;
                if i >= v.len() {
                    v.resize(i + 1, String::new());
                }
                v[i] = value;
            }
            self.slot = self.slot.saturating_add(self.stride);
        }
        Ok(())
    }
}

pub fn parse_namelists(text: &str) -> HashMap<String, Block> {
    let initial = Inputs::default();
    try_parse_namelists(text, None, |group, key| {
        Some(match (group, key) {
            ("files", "ifile") => (200, "inputs.in"),
            ("files", "ofile") => (200, "grtrans.out"),
            ("fluiddata", "fname") => (250, &initial.fname),
            ("emisdata", "ename") => (250, &initial.ename),
            ("emisdata", "stype") => (250, &initial.stype),
            ("general", "iname") => (250, &initial.iname),
            ("harm", "fdfile") => (250, &initial.fdfile),
            ("harm", "fgfile") => (250, &initial.fgfile),
            ("harm", "fhfile") => (250, &initial.fhfile),
            ("harm", "fsim") => (250, &initial.fsim),
            _ => return None,
        })
    })
    .unwrap_or_else(|err| panic!("{err}"))
}

pub(super) fn try_parse_namelists<'a>(
    text: &str,
    selected: Option<&str>,
    character_field: impl Fn(&str, &str) -> Option<(usize, &'a str)>,
) -> Result<HashMap<String, Block>, String> {
    let tokens = tokens(text)?;
    let mut blocks = HashMap::new();
    let mut i = 0;
    while i < tokens.len() {
        if !matches!(tokens[i], Token::Group) {
            i += 1;
            continue;
        }
        let Some(Token::Value(name)) = tokens.get(i + 1) else {
            break;
        };
        if selected.is_some_and(|wanted| !name.eq_ignore_ascii_case(wanted)) {
            i += 2;
            while i < tokens.len() && !matches!(tokens[i], Token::End | Token::Group) {
                i += 1;
            }
            continue;
        }
        let group = name.to_ascii_lowercase();
        let mut block = Block::new();
        let mut target = None;
        let mut need_value = true;
        i += 2;
        while i < tokens.len() {
            match &tokens[i] {
                Token::End => {
                    i += 1;
                    break;
                }
                Token::Group => {
                    if matches!(tokens.get(i+1),Some(Token::Value(s)) if s.eq_ignore_ascii_case("end"))
                    {
                        i += 2;
                    }
                    break;
                }
                Token::Value(s) if tokens.get(i + 1) == Some(&Token::Equal) => {
                    target = Some(Target::new(s, |key| character_field(&group, key))?);
                    need_value = true;
                    i += 2;
                    continue;
                }
                Token::Comma => {
                    if need_value {
                        if let Some(t) = target.as_mut() {
                            t.write(&mut block, "")?;
                        }
                    }
                    need_value = true;
                }
                Token::Value(s) => {
                    if let Some(t) = target.as_mut() {
                        t.write(&mut block, s)?;
                    }
                    need_value = false;
                }
                Token::Equal => return Err("missing namelist key".into()),
            }
            i += 1;
        }
        blocks.insert(group, block);
        if selected.is_some() {
            break;
        }
    }
    Ok(blocks)
}
