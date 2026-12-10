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

fn tokens(input: &str) -> Vec<Token> {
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
                            let c = chars.next().expect("unterminated namelist string");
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
    out
}

struct Target {
    name: String,
    slot: isize,
    end: isize,
    stride: isize,
}

impl Target {
    fn new(key: &str) -> Self {
        let (name, subscript) = key.split_once('(').map_or((key, None), |(name, s)| {
            (
                name,
                Some(s.strip_suffix(')').expect("unclosed namelist subscript")),
            )
        });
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
            assert!(parts.len() <= 3, "invalid namelist section");
            let index = |part: &str, default| {
                if part.is_empty() {
                    default
                } else {
                    part.parse::<isize>().expect("invalid namelist subscript")
                }
            };
            target.stride = parts.get(2).map_or(1, |p| index(p, 1));
            assert!(target.stride != 0, "zero namelist stride");
            let reverse = target.stride < 0;
            target.slot = index(parts[0], if reverse { len } else { 1 });
            target.end = parts
                .get(1)
                .map_or(len, |p| index(p, if reverse { 1 } else { len }));
            assert!(
                (1..=len).contains(&target.slot) && (1..=len).contains(&target.end),
                "namelist array bound outside {len}"
            );
        }
        target
    }

    fn write(&mut self, block: &mut Block, value: &str) {
        let (count, value) = value
            .split_once('*')
            .filter(|(n, _)| !n.is_empty() && n.bytes().all(|b| b.is_ascii_digit()))
            .map_or((1, value), |(n, v)| {
                (n.parse::<usize>().expect("invalid namelist repeat"), v)
            });
        assert!(count > 0, "invalid namelist repeat");
        for _ in 0..count {
            assert!(
                if self.stride > 0 {
                    self.slot <= self.end
                } else {
                    self.slot >= self.end
                },
                "too many values for {}",
                self.name
            );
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
    }
}

pub fn parse_namelists(text: &str) -> HashMap<String, Block> {
    let tokens = tokens(text);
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
                    target = Some(Target::new(s));
                    need_value = true;
                    i += 2;
                    continue;
                }
                Token::Comma => {
                    if need_value {
                        if let Some(t) = target.as_mut() {
                            t.write(&mut block, "");
                        }
                    }
                    need_value = true;
                }
                Token::Value(s) => {
                    if let Some(t) = target.as_mut() {
                        t.write(&mut block, s);
                    }
                    need_value = false;
                }
                Token::Equal => panic!("missing namelist key"),
            }
            i += 1;
        }
        blocks.insert(name.to_ascii_lowercase(), block);
    }
    blocks
}
