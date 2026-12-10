//! List-directed syntax for the rank-one arrays and scalar fields in GRTRANS.
use super::Block;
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

struct Target {
    name: String,
    slot: isize,
    end: isize,
    stride: isize,
}

impl Target {
    fn new(key: &str) -> Result<Self, String> {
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
        let mut target = Self {
            name,
            slot: 1,
            end: len,
            stride: 1,
        };
        if let Some(s) = subscript {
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
                let i = (self.slot - 1) as usize;
                if i >= v.len() {
                    v.resize(i + 1, String::new());
                }
                v[i] = value.to_string();
            }
            self.slot = self.slot.saturating_add(self.stride);
        }
        Ok(())
    }
}

pub fn parse_namelists(text: &str) -> HashMap<String, Block> {
    try_parse_namelists(text, None).unwrap_or_else(|err| panic!("{err}"))
}

pub(super) fn try_parse_namelists(
    text: &str,
    selected: Option<&str>,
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
                    target = Some(Target::new(s)?);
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
        blocks.insert(name.to_ascii_lowercase(), block);
        if selected.is_some() {
            break;
        }
    }
    Ok(blocks)
}
