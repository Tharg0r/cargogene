use std::{
    io::{self, BufRead},
    sync::atomic::AtomicBool,
};

use crate::{Emit, Entry, Format, Limits, check_cancel, invalid, source::Source};

#[derive(Debug, PartialEq)]
pub enum Token {
    Word(String),
    Quoted(String),
    Comment(String),
    Symbol(char),
    LineBreak,
}

#[derive(Debug)]
pub struct Statement {
    pub block: Option<String>,
    pub command: Option<String>,
    pub tokens: Vec<Token>,
}

#[derive(Debug)]
pub struct NexusTranslation {
    pub entries: Vec<(String, String)>,
}

#[derive(Debug)]
pub struct Tree {
    pub nodes: Vec<Node>,
    pub root: usize,
    pub name: Option<String>,
    pub default: bool,
    pub unrooted_command: bool,
}

#[derive(Debug, Default)]
pub struct Node {
    pub children: Vec<usize>,
    pub label: Option<String>,
    pub branch_length: Option<String>,
    pub comments: Vec<String>,
}

pub(crate) fn scan(
    source: &Source,
    limits: Limits,
    cancel: &AtomicBool,
    emit: &mut Emit,
) -> io::Result<()> {
    let mut input = source.reader()?;
    let nexus = source.format == Format::Nexus;
    if nexus {
        let mut signature = Vec::new();
        while let Some(byte) = peek(&mut input)? {
            if !byte.is_ascii_whitespace() && signature.len() < 6 {
                signature.push(byte);
            } else if !signature.is_empty() {
                break;
            }
            input.consume(1);
        }
        if !signature.eq_ignore_ascii_case(b"#NEXUS") {
            return Err(invalid("Missing NEXUS signature."));
        }
    }
    let mut block = None;
    let mut bytes = 0usize;
    let mut tokens = Vec::new();
    while let Some(byte) = peek(&mut input)? {
        check_cancel(cancel)?;
        input.consume(1);
        if byte == b';' {
            if nexus {
                nexus_statement(std::mem::take(&mut tokens), &mut block, emit)?;
            } else {
                emit(Entry::Tree(parse_tree(&tokens)?))?;
                tokens.clear();
            }
            bytes = 0;
            continue;
        }
        if nexus && byte == b'\n' {
            tokens.push(Token::LineBreak);
            if tokens.len() > limits.item_bytes / std::mem::size_of::<Token>() {
                return Err(invalid("The statement contains too many tokens."));
            }
        }
        if byte.is_ascii_whitespace() {
            continue;
        }
        let remaining = limits
            .item_bytes
            .checked_sub(bytes)
            .filter(|&n| n > 0)
            .ok_or_else(|| invalid("The statement exceeds the item size limit."))?;
        let (token, length) = token(byte, &mut input, remaining, cancel)?;
        bytes += length;
        tokens.push(token);
        if tokens.len() > limits.item_bytes / std::mem::size_of::<Token>() {
            return Err(invalid("The statement contains too many tokens."));
        }
    }
    if !tokens.is_empty() {
        if tokens
            .iter()
            .all(|token| matches!(token, Token::Comment(_) | Token::LineBreak))
        {
            emit(Entry::TreeStatement(Statement {
                block: block.clone(),
                command: None,
                tokens,
            }))?;
        } else {
            return Err(invalid("Missing tree or statement terminator."));
        }
    }
    if block.is_some() {
        return Err(invalid("Missing NEXUS block terminator."));
    }
    Ok(())
}

fn peek(input: &mut impl BufRead) -> io::Result<Option<u8>> {
    Ok(input.fill_buf()?.first().copied())
}

fn token(
    start: u8,
    input: &mut impl BufRead,
    limit: usize,
    cancel: &AtomicBool,
) -> io::Result<(Token, usize)> {
    let symbol = |byte| matches!(byte, b'(' | b')' | b':' | b',' | b'=' | b'*' | b'{' | b'}');
    if symbol(start) {
        return Ok((Token::Symbol(start.into()), 1));
    }
    let mut text = Vec::new();
    if start == b'\'' || start == b'[' {
        let mut depth = 1;
        while let Some(byte) = peek(input)? {
            check_cancel(cancel)?;
            input.consume(1);
            if start == b'\'' && byte == b'\'' {
                if peek(input)? == Some(b'\'') {
                    input.consume(1);
                } else {
                    depth = 0;
                    break;
                }
            }
            if start == b'[' {
                if byte == b'[' {
                    depth += 1;
                } else if byte == b']' {
                    depth -= 1;
                    if depth == 0 {
                        break;
                    }
                }
            }
            append(&mut text, byte, limit)?;
        }
        if depth != 0 {
            return Err(invalid("Unterminated tree comment or quoted value."));
        }
        let length = text.len() + 1;
        let text = String::from_utf8(text).map_err(invalid)?;
        return Ok((
            if start == b'[' {
                Token::Comment(text)
            } else {
                Token::Quoted(text)
            },
            length,
        ));
    }
    append(&mut text, start, limit)?;
    while let Some(byte) = peek(input)? {
        if byte.is_ascii_whitespace() || symbol(byte) || matches!(byte, b';' | b'[' | b'\'') {
            break;
        }
        check_cancel(cancel)?;
        input.consume(1);
        append(&mut text, byte, limit)?;
    }
    let length = text.len();
    Ok((
        Token::Word(String::from_utf8(text).map_err(invalid)?),
        length,
    ))
}

fn append(text: &mut Vec<u8>, byte: u8, limit: usize) -> io::Result<()> {
    if text.len() == limit {
        return Err(invalid("The token exceeds the item size limit."));
    }
    text.push(byte);
    Ok(())
}

fn word(token: &Token) -> Option<&str> {
    match token {
        Token::Word(text) | Token::Quoted(text) => Some(text),
        _ => None,
    }
}

fn decode_label(token: &Token) -> Option<String> {
    match token {
        Token::Word(text) => Some(text.replace('_', " ")),
        Token::Quoted(text) => Some(text.clone()),
        _ => None,
    }
}

fn nexus_statement(
    tokens: Vec<Token>,
    block: &mut Option<String>,
    emit: &mut Emit,
) -> io::Result<()> {
    let mut values = tokens
        .iter()
        .filter(|t| !matches!(t, Token::Comment(_) | Token::LineBreak));
    let command = values
        .next()
        .and_then(word)
        .unwrap_or("")
        .to_ascii_uppercase();
    let mut statement_block = block.clone();
    match command.as_str() {
        "BEGIN" => {
            if block.is_some() {
                return Err(invalid("Unexpected nested NEXUS block."));
            }
            *block = Some(
                values
                    .next()
                    .and_then(word)
                    .ok_or_else(|| invalid("Missing NEXUS block name."))?
                    .to_ascii_uppercase(),
            );
            statement_block.clone_from(block);
        }
        "END" | "ENDBLOCK" => {
            if block.take().is_none() {
                return Err(invalid("Unexpected NEXUS block terminator."));
            }
        }
        "TRANSLATE" if block.as_deref() == Some("TREES") => {
            let mut entries = Vec::new();
            while let Some(key) = values.next() {
                let name =
                    decode_label(key).ok_or_else(|| invalid("Invalid NEXUS translation key."))?;
                let label = values
                    .next()
                    .and_then(decode_label)
                    .ok_or_else(|| invalid("Missing NEXUS translation label."))?;
                entries.push((name, label));
                match values.next() {
                    Some(Token::Symbol(',')) => (),
                    None => break,
                    _ => return Err(invalid("Invalid NEXUS translation separator.")),
                }
            }
            emit(Entry::TreeTranslation(NexusTranslation { entries }))?;
        }
        "TREE" | "UTREE" if block.as_deref() == Some("TREES") => {
            let equals = tokens
                .iter()
                .position(|t| *t == Token::Symbol('='))
                .ok_or_else(|| invalid("Missing NEXUS tree definition."))?;
            let first = values.next();
            let default = first == Some(&Token::Symbol('*'));
            let name = if default { values.next() } else { first };
            let name = name
                .and_then(decode_label)
                .ok_or_else(|| invalid("Missing NEXUS tree name."))?;
            let mut tree = parse_tree(&tokens[equals + 1..])?;
            tree.name = Some(name);
            tree.default = default;
            tree.unrooted_command = command == "UTREE";
            emit(Entry::Tree(tree))?;
        }
        _ => (),
    }
    emit(Entry::TreeStatement(Statement {
        block: statement_block,
        command: (!command.is_empty()).then_some(command),
        tokens,
    }))
}

fn parse_tree(tokens: &[Token]) -> io::Result<Tree> {
    let mut nodes = vec![Node::default()];
    let mut stack = vec![0];
    let mut current = 0;
    let mut pending_child = false;
    let mut expect_length = false;
    let mut closed = false;
    let mut content = false;

    for token in tokens {
        if *token == Token::LineBreak {
            continue;
        }
        if pending_child {
            current = add_child(&mut nodes, *stack.last().unwrap());
            pending_child = false;
            closed = false;
        }
        let node = &mut nodes[current];
        if let Token::Comment(text) = token {
            node.comments.push(text.clone());
            continue;
        }
        if expect_length {
            let length = word(token).ok_or_else(|| invalid("Missing Newick branch length."))?;
            if !length.parse::<f64>().is_ok_and(f64::is_finite) {
                return Err(invalid("Invalid Newick branch length."));
            }
            node.branch_length = Some(length.to_owned());
            expect_length = false;
            continue;
        }
        content = true;
        match token {
            Token::Symbol('(')
                if !closed && node.label.is_none() && node.branch_length.is_none() =>
            {
                stack.push(current);
                pending_child = true;
            }
            Token::Symbol(',') if stack.len() > 1 => pending_child = true,
            Token::Symbol(')') if stack.len() > 1 => {
                current = stack.pop().unwrap();
                closed = true;
            }
            Token::Symbol(':') if node.branch_length.is_none() => expect_length = true,
            Token::Word(_) | Token::Quoted(_)
                if node.label.is_none() && node.branch_length.is_none() =>
            {
                node.label = decode_label(token);
            }
            _ => return Err(invalid("Unexpected Newick token.")),
        }
    }

    if expect_length || stack.len() != 1 || !content {
        return Err(invalid("Incomplete Newick tree."));
    }
    Ok(Tree {
        nodes,
        root: 0,
        name: None,
        default: false,
        unrooted_command: false,
    })
}

fn add_child(nodes: &mut Vec<Node>, parent: usize) -> usize {
    let child = nodes.len();
    nodes.push(Node::default());
    nodes[parent].children.push(child);
    child
}
