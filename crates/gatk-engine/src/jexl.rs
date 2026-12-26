// SPDX-License-Identifier: Apache-2.0
//
// Portions of this file are translated to Rust from code licensed under the Apache
// License, Version 2.0: Apache Commons JEXL.
// Copyright 2001-2011 The Apache Software Foundation
// Licensed under the Apache License, Version 2.0 (the "License"); you may not use
// this file except in compliance with the License. You may obtain a copy of the License at
// http://www.apache.org/licenses/LICENSE-2.0 or in THIRD-PARTY-NOTICES. Unless required by
// applicable law or agreed to in writing, software distributed under the License is
// distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND.
// Changed: translated from Java to Rust by Benjamin Demaille, 2026.

//! Ported from `org.apache.commons.jexl2` 2.1.1, the version GATK 4.6.2.0 pins: the `Parser`
//! number-literal rules, `JexlArithmetic`, and the `Interpreter` nodes an expression over read
//! attributes can reach.
//!
//! This exists for one filter, `JexlExpressionReadTagValueFilter`, but the semantics are not the
//! filter's: they are a general-purpose expression language's, and the surprising parts all come
//! from how it coerces types it was never given.
//!
//! # What the filter hands it
//!
//! Every attribute arrives as a **String**, because the filter's context calls
//! `read.getAttributeAsString(name)`. So `NM > 3` is a String against an Integer, and which of
//! `JexlArithmetic.compare`'s six branches runs is decided by the *literal's* type rather than by
//! the attribute's:
//!
//!  * `NM > 3`: `3` is an `Integer`, `isNumberable` is true, so both sides go through `toLong` and
//!    the comparison is integral. `toLong("30")` is `Long.parseLong`, which **throws** on a
//!    non-numeric attribute rather than answering false;
//!  * `NM > 3.5`: `3.5` is a `Float`, not a Double, because `setReal` defaults to `Float`. So
//!    `isFloatingPoint` is true and both sides go through `toDouble`, where an empty string is
//!    `NaN` and a non-numeric string throws;
//!  * `NM > '3'`: neither side is a number, so it is a **lexicographic** String comparison, and
//!    `"30" > "3"` is true for a different reason than `30 > 3` is.
//!
//! # The upstream bug this reproduces
//!
//! `JexlArithmetic.toLong(Object)` reads:
//!
//! ```java
//! } else if (val instanceof Double) {
//!     if (!Double.isNaN(((Double) val).doubleValue())) {
//!         return 0;
//!     } else {
//!         return ((Double) val).longValue();
//!     }
//! }
//! ```
//!
//! The test is inverted: a Double that is *not* NaN coerces to `0`, and a NaN one coerces to
//! `(long) NaN`, which is also `0`. Every Double is therefore `0L` in an integral context. It is
//! reproduced here rather than corrected, and pinned by the conformance suite.
//!
//! # What this refuses rather than guesses
//!
//! Arbitrary-precision literals (`1h`, `1.5b`) and results beyond `i128` are refused with
//! [`JexlError::Unsupported`]. A wrong answer would be indistinguishable from a right one in a
//! filter that returns a boolean; a refusal is not.

use htsjdk_vcf::genotype_likelihoods::parse_java_double;
use std::collections::HashMap;
use std::sync::OnceLock;

/// A JEXL value. The variants are the Java classes, because the class is what the arithmetic
/// dispatches on.
#[derive(Debug, Clone, PartialEq)]
pub enum Value {
    Null,
    Bool(bool),
    /// `java.lang.Integer`.
    Int(i32),
    /// `java.lang.Long`.
    Long(i64),
    /// `java.lang.Float`. The default type of a real literal, which is why it is separate.
    Float(f32),
    /// `java.lang.Double`.
    Double(f64),
    Str(String),
    /// An array literal, `[1, 'a']`.
    List(Vec<Value>),
    /// Any other Java object a context hands over, as far as an expression sees one.
    Object(Object),
}

/// A Java object: what an expression can do with one is compare its text, count it or take an
/// element of it. Its methods are the [`MethodResolver`]'s.
#[derive(Debug, Clone, PartialEq)]
pub struct Object {
    pub class: &'static str,
    /// `toString()`; `None` where the port does not write it.
    pub text: Option<String>,
    /// What a `List` or an array holds.
    pub items: Option<Vec<Value>>,
}

/// What an evaluation can refuse.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum JexlError {
    /// The expression did not parse.
    Parse(String),
    /// `ArithmeticException`, which `setLenient(false)` makes the reference throw rather than
    /// swallow. Includes `NumberFormatException` from the coercions, which reaches the caller the
    /// same way.
    Arithmetic(String),
    /// `NumberFormatException`, which is a distinct variant because `add` catches it and
    /// concatenates while every other operator lets it out as an `ArithmeticException`.
    NumberFormat(String),
    /// `JexlException.Variable`: the context has no such name, and the engine is strict.
    UndefinedVariable(String),
    /// A construct this port refuses rather than approximating.
    Unsupported(String),
    /// `JexlException`: a method called on null, which the strict engine throws rather than
    /// answering null.
    NullReceiver(String),
    /// `JexlException` around what a method or an element read threw.
    Invocation(String),
    /// What the context itself throws when a name is asked of it: the class and the message.
    Thrown(&'static str, String),
}

/// What the strict engine says of a property that is null.
pub const NO_PROPERTY: &str = "inaccessible or unknown property";

impl JexlError {
    /// The class and the message of what `JexlEngine.createExpression` throws.
    pub fn thrown_by_the_parser(&self) -> (&'static str, String) {
        match self {
            JexlError::Parse(message) if message.contains(" tokenization error ") => (
                "org.apache.commons.jexl2.JexlException$Tokenization",
                message.clone(),
            ),
            JexlError::Parse(message) => (
                "org.apache.commons.jexl2.JexlException$Parsing",
                message.clone(),
            ),
            other => (
                "org.apache.commons.jexl2.JexlException",
                format!("{other:?}"),
            ),
        }
    }
}

impl Value {
    /// `JexlArithmetic.isFloatingPoint`: the *object* is a Float or a Double. A numeric-looking
    /// String is not, which is the whole reason `NM > 3` and `NM > 3.5` take different branches.
    fn is_floating_point(&self) -> bool {
        matches!(self, Value::Float(_) | Value::Double(_))
    }

    /// `JexlArithmetic.isNumberable`: Integer, Long, Byte, Short or Character. Not Float, not
    /// Double, not String.
    fn is_numberable(&self) -> bool {
        matches!(self, Value::Int(_) | Value::Long(_))
    }

    fn is_string(&self) -> bool {
        matches!(self, Value::Str(_))
    }
}

/// `JexlArithmetic.toBoolean` under `setLenient(false)`: a null operand throws. Any text but the
/// empty one and `false` is true, `0` included.
fn to_boolean(value: &Value) -> Result<bool, JexlError> {
    match value {
        Value::Null => Err(JexlError::Arithmetic("jexl.null".into())),
        Value::Bool(b) => Ok(*b),
        Value::Int(i) => Ok(*i != 0),
        Value::Long(l) => Ok(*l != 0),
        Value::Float(f) => Ok(!f.is_nan() && *f != 0.0),
        Value::Double(d) => Ok(!d.is_nan() && *d != 0.0),
        Value::Str(s) => Ok(!s.is_empty() && s != "false"),
        Value::List(_) | Value::Object(_) => Ok(false),
    }
}

/// `JexlArithmetic.toDouble`.
fn to_double(value: &Value) -> Result<f64, JexlError> {
    match value {
        Value::Null => Err(JexlError::Arithmetic("jexl.null".into())),
        Value::List(_) | Value::Object(_) => {
            Err(JexlError::Arithmetic("Double coercion: an object".into()))
        }
        Value::Double(d) => Ok(*d),
        // `Double.parseDouble(String.valueOf(val))` rather than `doubleValue()`, so that a Float
        // goes through its own `toString` and widens the way the printed value reads rather than
        // the way the bits do: 6.4f becomes 6.4, not 6.400000095367432.
        Value::Float(f) => format_float(*f)
            .parse::<f64>()
            .map_err(|_| JexlError::Arithmetic(format!("Double coercion: {f}"))),
        Value::Int(i) => Ok(*i as f64),
        Value::Long(l) => Ok(*l as f64),
        Value::Bool(b) => Ok(if *b { 1.0 } else { 0.0 }),
        Value::Str(s) => {
            let trimmed = s.trim();
            if trimmed.is_empty() {
                Ok(f64::NAN)
            } else {
                // `Double.parseDouble` quotes the text without the space around it.
                parse_java_double(trimmed).ok_or_else(|| {
                    JexlError::NumberFormat(format!("For input string: \"{trimmed}\""))
                })
            }
        }
    }
}

/// `JexlArithmetic.toLong`, inverted Double test included. See the module doc.
fn to_long(value: &Value) -> Result<i64, JexlError> {
    match value {
        Value::Null => Err(JexlError::Arithmetic("jexl.null".into())),
        // The upstream inversion: not-NaN yields 0, and NaN yields (long) NaN, which is 0 too.
        Value::Double(_) => Ok(0),
        Value::List(_) | Value::Object(_) => {
            Err(JexlError::Arithmetic("Long coercion: an object".into()))
        }
        Value::Float(f) => Ok(*f as i64),
        Value::Int(i) => Ok(*i as i64),
        Value::Long(l) => Ok(*l),
        Value::Bool(b) => Ok(if *b { 1 } else { 0 }),
        Value::Str(s) => {
            if s.is_empty() {
                Ok(0)
            } else {
                // `Long.parseLong`, which does not trim and does not accept a decimal point.
                parse_java_long(s)
                    .ok_or_else(|| JexlError::NumberFormat(format!("For input string: \"{s}\"")))
            }
        }
    }
}

/// `JexlArithmetic.toString`: a NaN Double prints as the empty string, everything else through
/// `String.valueOf`.
pub fn to_jexl_string(value: &Value) -> Result<String, JexlError> {
    match value {
        Value::Null => Err(JexlError::Arithmetic("jexl.null".into())),
        // An array prints its identity hash.
        Value::List(_) => Err(JexlError::Unsupported("the text of an array".into())),
        Value::Object(object) => (object.text.clone())
            .ok_or_else(|| JexlError::Unsupported(format!("the text of a {}", object.class))),
        Value::Double(d) if d.is_nan() => Ok(String::new()),
        Value::Double(d) => Ok(format_double(*d)),
        Value::Float(f) => Ok(format_float(*f)),
        Value::Int(i) => Ok(i.to_string()),
        Value::Long(l) => Ok(l.to_string()),
        Value::Bool(b) => Ok(b.to_string()),
        Value::Str(s) => Ok(s.clone()),
    }
}

/// `Long.parseLong`: optional sign, then digits, no whitespace, no separators.
fn parse_java_long(text: &str) -> Option<i64> {
    let bytes = text.as_bytes();
    let (start, negative) = match bytes.first() {
        Some(b'-') => (1, true),
        Some(b'+') => (1, false),
        _ => (0, false),
    };
    if start >= bytes.len() {
        return None;
    }
    if !bytes[start..].iter().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let magnitude: i64 = text[start..].parse().ok()?;
    Some(if negative { -magnitude } else { magnitude })
}

/// `Float.toString`, as the pinned Java 17 prints it (htsjdk-rs decision 0046). Rust's `{}`
/// is not it: it never switches to `E` notation and does not always pick Java's digits.
fn format_float(value: f32) -> String {
    jmath::to_string::float_to_string(value)
}

/// `Double.toString`, as for [`format_float`].
fn format_double(value: f64) -> String {
    jmath::to_string::double_to_string(value)
}

/// `JexlArithmetic.compare(left, right, operator)`: the branch order is the behaviour.
fn compare(left: &Value, right: &Value, operator: &str) -> Result<i32, JexlError> {
    if matches!(left, Value::Null) || matches!(right, Value::Null) {
        return Err(not_compared(left, right, operator));
    }
    if left.is_floating_point() || right.is_floating_point() {
        let lhs = to_double(left)?;
        let rhs = to_double(right)?;
        // NaN sorts below everything, and two NaNs are equal. Java's own comparators say the same
        // and Rust's `partial_cmp` says neither, so the branch is written out.
        return Ok(if lhs.is_nan() {
            if rhs.is_nan() {
                0
            } else {
                -1
            }
        } else if rhs.is_nan() {
            1
        } else if lhs < rhs {
            -1
        } else if lhs > rhs {
            1
        } else {
            0
        });
    }
    if left.is_numberable() || right.is_numberable() {
        let lhs = to_long(left)?;
        let rhs = to_long(right)?;
        return Ok(match lhs.cmp(&rhs) {
            std::cmp::Ordering::Less => -1,
            std::cmp::Ordering::Greater => 1,
            std::cmp::Ordering::Equal => 0,
        });
    }
    if left.is_string() || right.is_string() {
        // `String.compareTo`, which compares UTF-16 code units. For the ASCII a tag can hold this
        // is byte order.
        let lhs = to_jexl_string(left)?;
        let rhs = to_jexl_string(right)?;
        return Ok(match compare_java_strings(&lhs, &rhs) {
            d if d < 0 => -1,
            d if d > 0 => 1,
            _ => 0,
        });
    }
    if operator == "==" {
        return Ok(if left == right { 0 } else { -1 });
    }
    // `Comparable.compareTo`, which is `Boolean`'s: false before true.
    match (left, right) {
        (Value::Bool(lhs), Value::Bool(rhs)) => return Ok(lhs.cmp(rhs) as i32),
        // Its ClassCastException names the module and the class loader.
        (Value::Bool(_), _) | (Value::List(_), Value::Bool(_)) => {
            return Err(JexlError::Unsupported("a boolean and a list".into()))
        }
        // Some are `Comparable` and some are not.
        (Value::Object(_), _) | (_, Value::Object(_)) => {
            return Err(JexlError::Unsupported("the order of two objects".into()))
        }
        _ => {}
    }
    Err(not_compared(left, right, operator))
}

/// The `ArithmeticException` of two values without an order.
fn not_compared(left: &Value, right: &Value, operator: &str) -> JexlError {
    JexlError::Arithmetic(format!(
        "Object comparison:({} {operator} {})",
        concatenated(left),
        concatenated(right)
    ))
}

/// A value as `+` writes it after a string in Java. An array would print its identity hash, which
/// no user sees: `thrown` answers with the place of the operator, not with this text.
fn concatenated(value: &Value) -> String {
    match value {
        Value::Null => "null".to_string(),
        Value::Double(d) if d.is_nan() => "NaN".to_string(),
        _ => to_jexl_string(value).unwrap_or_else(|_| "an object".to_string()),
    }
}

/// `String.compareTo`: the difference of the first differing char, else of the lengths. The sign
/// is all the caller uses, but the reference returns the difference and so does this.
fn compare_java_strings(left: &str, right: &str) -> i32 {
    for (a, b) in left.chars().zip(right.chars()) {
        if a != b {
            return a as i32 - b as i32;
        }
    }
    left.chars().count() as i32 - right.chars().count() as i32
}

/// `JexlArithmetic.equals`: identity, then null, then Boolean, then `compare(..., "==")`.
fn jexl_equals(left: &Value, right: &Value) -> Result<bool, JexlError> {
    if let (Value::Object(one), Value::Object(other)) = (left, right) {
        if one.text.is_none() || other.text.is_none() {
            return Err(JexlError::Unsupported(format!(
                "two {} compared",
                one.class
            )));
        }
    }
    if left == right {
        return Ok(true);
    }
    if matches!(left, Value::Null) || matches!(right, Value::Null) {
        return Ok(false);
    }
    if matches!(left, Value::Bool(_)) || matches!(right, Value::Bool(_)) {
        return Ok(to_boolean(left)? == to_boolean(right)?);
    }
    Ok(compare(left, right, "==")? == 0)
}

/// `lessThan`, `greaterThan` and the two inclusive ones, whose null handling differs from
/// `equals`: a null operand is *false* rather than an error, and `left == right` short-circuits to
/// true for the inclusive pair and false for the strict pair.
fn relational(left: &Value, right: &Value, operator: &str) -> Result<bool, JexlError> {
    let inclusive = operator == "<=" || operator == ">=";
    // Two lists alike are still two objects.
    if left == right && !matches!(left, Value::List(_)) {
        return Ok(inclusive);
    }
    if matches!(left, Value::Null) || matches!(right, Value::Null) {
        return Ok(false);
    }
    let ordering = compare(left, right, operator)?;
    Ok(match operator {
        "<" => ordering < 0,
        ">" => ordering > 0,
        "<=" => ordering <= 0,
        ">=" => ordering >= 0,
        _ => unreachable!("relational called with {operator}"),
    })
}

// ---------------------------------------------------------------------------------------------
// The expression tree, and the recursive-descent parser that builds it.
// ---------------------------------------------------------------------------------------------

#[derive(Debug, Clone)]
enum Node {
    /// A literal, and a number's text, which an error message shows as it was written.
    Literal(Value, String),
    Identifier(String),
    /// Parentheses: `ASTReferenceExpression`, kept because an error message shows them.
    Group(Box<Node>),
    Not(Box<Node>),
    Negate(Box<Node>),
    /// `~x`.
    Complement(Box<Node>),
    And(Box<Node>, Box<Node>),
    Or(Box<Node>, Box<Node>),
    Binary(&'static str, Box<Node>, Box<Node>),
    /// `=~`, and `!~` when negated, with the pattern a literal right side compiles to.
    Match(bool, Box<Node>, Box<Node>, OnceLock<Option<regex::Regex>>),
    /// `a ? b : c`, or `a ?: c` without the middle one.
    Ternary(Box<Node>, Option<Box<Node>>, Box<Node>),
    /// `empty(x)` and `empty x`, a JEXL built-in rather than a method call.
    Empty(Box<Node>),
    /// `size(x)`, a built-in too.
    Size(Box<Node>),
    /// `[a, b]`.
    List(Vec<Node>),
    /// `receiver.method(args)`. `x[0]` is a call of [`ELEMENT`], and `x.0` and `x.name` of what
    /// follows the name, dot and all.
    Call(Box<Node>, String, Vec<Node>),
}

/// The method `x[0]` stands for in a chain.
pub const ELEMENT: &str = "[]";

/// The method `x = 1` stands for: which contexts let a name be set is theirs to say.
pub const ASSIGN: &str = "=";

#[derive(Debug, Clone, PartialEq)]
enum Token {
    /// `None` for what only a `BigInteger` or a `BigDecimal` holds.
    Number(Option<Value>),
    Str(String),
    Ident(String),
    Symbol(&'static str),
    /// What no token begins with, refused only once the parser gets there.
    Bad(String),
    /// The end, which JavaCC places on the last character.
    End,
}

/// A token, its text and the column of its first character.
#[derive(Debug, Clone)]
struct Placed {
    token: Token,
    image: String,
    column: usize,
}

/// `JexlException.parserError`: where the message points and the piece of `shown` around it.
fn parser_error(image: &str, kind: &str, shown: &str, column: usize) -> JexlError {
    let shown: Vec<char> = shown.chars().collect();
    let piece = if shown.len() < 10 {
        format!("in '{}'", shown.iter().collect::<String>())
    } else {
        let begin = column.saturating_sub(5);
        let end = (if column < 5 { column + 10 } else { column + 5 }).min(shown.len());
        // Java's `substring` throws where the piece begins beyond the text.
        let piece: String = shown[begin.min(end)..end].iter().collect();
        format!("near '... {piece} ...'")
    };
    JexlError::Parse(format!("{image}@1:{column} {kind} error {piece}"))
}

/// The words that are operators or literals to the tokenizer, and the symbol each stands for.
const WORDS: &[(&str, &str)] = &[
    ("and", "&&"),
    ("or", "||"),
    ("not", "!"),
    ("eq", "=="),
    ("ne", "!="),
    ("lt", "<"),
    ("le", "<="),
    ("gt", ">"),
    ("ge", ">="),
    ("div", "/"),
    ("mod", "%"),
    ("empty", "empty"),
    ("size", "size"),
    ("null", "null"),
    ("true", "true"),
    ("false", "false"),
    ("if", "if"),
    ("else", "else"),
    ("for", "for"),
    ("foreach", "foreach"),
    ("while", "while"),
    ("new", "new"),
    ("var", "var"),
    ("return", "return"),
];

/// Longest first, as JavaCC takes them.
const SYMBOLS: &[&str] = &[
    "==", "!=", "<=", ">=", "&&", "||", "=~", "!~", "?:", "<", ">", "!", "+", "-", "*", "/", "%",
    "(", ")", ".", ",", "?", ":", ";", "=", "&", "|", "^", "~", "[", "]", "{", "}",
];

/// How many characters of `text` its first number takes: `0x1F`, an octal, a decimal or a real with
/// digits on both sides of its point, and the letter of its class.
fn number_length(text: &[char]) -> usize {
    let digits = |from: usize, wanted: fn(&char) -> bool| {
        from + text[from..].iter().take_while(|c| wanted(c)).count()
    };
    let decimal = |from: usize| digits(from, char::is_ascii_digit);
    let one_of = |at: usize, letters: &str| text.get(at).is_some_and(|c| letters.contains(*c));
    let whole = decimal(0);
    if one_of(whole, ".") && decimal(whole + 1) > whole + 1 {
        let mut end = decimal(whole + 1);
        if one_of(end, "eE") {
            let sign = end + 1 + usize::from(one_of(end + 1, "+-"));
            if sign <= text.len() && decimal(sign) > sign {
                end = decimal(sign);
            }
        }
        return end + usize::from(one_of(end, "fFdDbB"));
    }
    let end = if text[0] != '0' {
        whole
    } else if one_of(1, "xX") && digits(2, char::is_ascii_hexdigit) > 2 {
        digits(2, char::is_ascii_hexdigit)
    } else {
        digits(0, |c| matches!(c, '0'..='7'))
    };
    end + usize::from(one_of(end, "lLhH"))
}

/// The tokens, up to the first one refused.
fn tokenize(text: &str) -> Vec<Placed> {
    let mut tokens = Vec::new();
    if let Err(error) = tokens_of(text, &mut tokens) {
        let JexlError::Parse(message) = error else {
            unreachable!("the tokenizer refuses a text and nothing else")
        };
        tokens.push(Placed {
            token: Token::Bad(message),
            image: String::new(),
            column: 0,
        });
    }
    tokens.push(Placed {
        token: Token::End,
        image: String::new(),
        column: text.trim_matches(|c| c <= ' ').chars().count(),
    });
    tokens
}

fn tokens_of(text: &str, tokens: &mut Vec<Placed>) -> Result<(), JexlError> {
    // `JexlEngine.cleanExpression`: the columns are those of the trimmed text.
    let bytes: Vec<char> = text.trim_matches(|c| c <= ' ').chars().collect();
    let mut i = 0;
    // `TokenMgrError` counts the character it stopped at.
    let lexical = |at: usize| Err(parser_error("", "tokenization", text, at + 1));
    while i < bytes.len() {
        let c = bytes[i];
        if c.is_whitespace() {
            i += 1;
            continue;
        }
        let rest: String = bytes[i..].iter().take(2).collect();
        if rest == "//" || rest == "##" {
            i += bytes[i..].iter().take_while(|c| **c != '\n').count();
            continue;
        }
        if rest == "/*" {
            let body: String = bytes[i + 2..].iter().collect();
            if let Some(end) = body.find("*/") {
                i += 2 + body[..end].chars().count() + 2;
                continue;
            }
        }
        let start = i;
        let token = if c.is_ascii_digit() {
            i += number_length(&bytes[i..]);
            let literal: String = bytes[start..i].iter().collect();
            Token::Number(parse_number_literal(&literal))
        } else if c == '\'' || c == '"' {
            i += 1;
            let mut value = String::new();
            // `StringParser.read`: the quote and the backslash are unescaped, `\uXXXX` is read, and
            // any other escape is kept as it is.
            while i < bytes.len() && bytes[i] != c {
                if bytes[i] == '\\' && i + 1 < bytes.len() {
                    let hex: String = bytes[i + 2..].iter().take(4).collect();
                    let unicode = (bytes[i + 1] == 'u' && hex.len() == 4)
                        .then(|| u32::from_str_radix(&hex, 16).ok().and_then(char::from_u32));
                    if let Some(Some(unicode)) = unicode {
                        value.push(unicode);
                        i += 6;
                        continue;
                    }
                    if !matches!(bytes[i + 1], '\\' | '\'' | '"') {
                        value.push('\\');
                    }
                    i += 1;
                }
                value.push(bytes[i]);
                i += 1;
            }
            if i >= bytes.len() {
                return lexical(bytes.len());
            }
            i += 1;
            Token::Str(value)
        } else if c.is_ascii_alphabetic() || matches!(c, '_' | '$' | '@') {
            while i < bytes.len()
                && (bytes[i].is_ascii_alphanumeric() || matches!(bytes[i], '_' | '$' | '@'))
            {
                i += 1;
            }
            let word: String = bytes[start..i].iter().collect();
            match WORDS.iter().find(|(name, _)| *name == word) {
                Some((_, symbol)) => Token::Symbol(symbol),
                None => Token::Ident(word),
            }
        } else if let Some(symbol) = SYMBOLS.iter().find(|symbol| rest.starts_with(**symbol)) {
            i += symbol.len();
            Token::Symbol(symbol)
        } else {
            // `#` opens a register, which wants digits and then the end of it.
            let register = bytes[i + 1..].iter().take_while(|c| c.is_ascii_digit());
            let passed = if c == '#' { 1 + register.count() } else { 0 };
            return lexical(i + passed + usize::from(c.is_alphabetic()));
        };
        tokens.push(Placed {
            token,
            image: bytes[start..i].iter().collect(),
            column: start + 1,
        });
    }
    Ok(())
}

/// `ASTNumberLiteral.setNatural` and `setReal`.
///
/// The default classes are the surprise: a whole number is an **Integer** (widening to Long then
/// BigInteger only if it does not fit), and a real is a **Float**, not a Double. Both decide which
/// branch of `compare` a comparison against a String attribute takes.
fn parse_number_literal(text: &str) -> Option<Value> {
    let last = text.chars().last().map(|c| c.to_ascii_lowercase());
    if text.contains('.') {
        let real = text.trim_end_matches(|c: char| "fFdDbB".contains(c));
        return match last {
            Some('b') => None,
            Some('d') => real.parse().map(Value::Double).ok(),
            _ => real.parse().map(Value::Float).ok(),
        };
    }
    let whole = text.trim_end_matches(|c: char| "lLhH".contains(c));
    let hex = whole
        .strip_prefix("0x")
        .or_else(|| whole.strip_prefix("0X"));
    let (digits, base) = match (hex, whole.strip_prefix('0')) {
        (Some(hex), _) => (hex, 16),
        (None, Some(octal)) if !octal.is_empty() => (octal, 8),
        _ => (whole, 10),
    };
    let long = || i64::from_str_radix(digits, base).map(Value::Long).ok();
    match last {
        Some('l') => long(),
        Some('h') => None,
        _ => (i32::from_str_radix(digits, base).map(Value::Int).ok()).or_else(long),
    }
}

struct Parser<'a> {
    text: &'a str,
    tokens: Vec<Placed>,
    position: usize,
}

impl Parser<'_> {
    fn peek(&self) -> &Token {
        &self.tokens[self.position].token
    }

    /// `ParseException` on the token that does not fit.
    fn unexpected(&self) -> JexlError {
        match self.peek() {
            Token::Bad(message) => JexlError::Parse(message.clone()),
            _ => parser_error("", "parsing", self.text, self.tokens[self.position].column),
        }
    }

    fn unsupported<T>(&self, what: &str) -> Result<T, JexlError> {
        Err(JexlError::Unsupported(format!("{what} in {}", self.text)))
    }

    fn eat_symbol(&mut self, symbol: &str) -> bool {
        let found = matches!(self.peek(), Token::Symbol(s) if *s == symbol);
        self.position += usize::from(found);
        found
    }

    fn eat_any(&mut self, symbols: &[&'static str]) -> Option<&'static str> {
        symbols.iter().copied().find(|one| self.eat_symbol(one))
    }

    fn expect(&mut self, symbol: &str) -> Result<(), JexlError> {
        match self.eat_symbol(symbol) {
            true => Ok(()),
            false => Err(self.unexpected()),
        }
    }

    /// `Expression`: an assignment, or what it could have assigned.
    fn parse_expression(&mut self) -> Result<Node, JexlError> {
        let condition = self.parse_or()?;
        let node = if self.eat_symbol("?") {
            let yes = self.parse_expression()?;
            self.expect(":")?;
            let no = self.parse_expression()?;
            Node::Ternary(Box::new(condition), Some(Box::new(yes)), Box::new(no))
        } else if self.eat_symbol("?:") {
            let no = self.parse_expression()?;
            Node::Ternary(Box::new(condition), None, Box::new(no))
        } else {
            condition
        };
        if self.eat_symbol("=") {
            let value = self.parse_expression()?;
            return Ok(Node::Call(Box::new(node), ASSIGN.to_string(), vec![value]));
        }
        Ok(node)
    }

    fn parse_or(&mut self) -> Result<Node, JexlError> {
        let mut left = self.parse_and()?;
        while self.eat_symbol("||") {
            left = Node::Or(Box::new(left), Box::new(self.parse_and()?));
        }
        Ok(left)
    }

    fn parse_and(&mut self) -> Result<Node, JexlError> {
        let mut left = self.parse_bits(&["|", "^", "&"])?;
        while self.eat_symbol("&&") {
            left = Node::And(Box::new(left), Box::new(self.parse_bits(&["|", "^", "&"])?));
        }
        Ok(left)
    }

    /// `|`, then `^`, then `&`, each binding tighter than the one before it.
    fn parse_bits(&mut self, operators: &[&'static str]) -> Result<Node, JexlError> {
        let Some((first, tighter)) = operators.split_first() else {
            return self.parse_equality();
        };
        let mut left = self.parse_bits(tighter)?;
        while self.eat_symbol(first) {
            left = Node::Binary(first, Box::new(left), Box::new(self.parse_bits(tighter)?));
        }
        Ok(left)
    }

    /// At most one operator: `a == b == c` does not parse there.
    fn parse_equality(&mut self) -> Result<Node, JexlError> {
        let left = self.parse_relational()?;
        match self.eat_any(&["==", "!="]) {
            Some(operator) => {
                let right = Box::new(self.parse_relational()?);
                Ok(Node::Binary(operator, Box::new(left), right))
            }
            None => Ok(left),
        }
    }

    /// At most one operator, as for [`Parser::parse_equality`].
    fn parse_relational(&mut self) -> Result<Node, JexlError> {
        let left = self.parse_additive()?;
        let Some(operator) = self.eat_any(&["<=", ">=", "<", ">", "=~", "!~"]) else {
            return Ok(left);
        };
        let (left, right) = (Box::new(left), Box::new(self.parse_additive()?));
        Ok(match operator {
            "=~" => Node::Match(false, left, right, OnceLock::new()),
            "!~" => Node::Match(true, left, right, OnceLock::new()),
            _ => Node::Binary(operator, left, right),
        })
    }

    fn parse_additive(&mut self) -> Result<Node, JexlError> {
        let mut left = self.parse_multiplicative()?;
        while let Some(operator) = self.eat_any(&["+", "-"]) {
            let right = Box::new(self.parse_multiplicative()?);
            left = Node::Binary(operator, Box::new(left), right);
        }
        Ok(left)
    }

    fn parse_multiplicative(&mut self) -> Result<Node, JexlError> {
        let mut left = self.parse_unary()?;
        while let Some(operator) = self.eat_any(&["*", "/", "%"]) {
            left = Node::Binary(operator, Box::new(left), Box::new(self.parse_unary()?));
        }
        Ok(left)
    }

    fn parse_unary(&mut self) -> Result<Node, JexlError> {
        Ok(match self.eat_any(&["!", "-", "~"]) {
            Some("!") => Node::Not(Box::new(self.parse_unary()?)),
            Some("-") => Node::Negate(Box::new(self.parse_unary()?)),
            Some(_) => Node::Complement(Box::new(self.parse_unary()?)),
            None => self.parse_primary()?,
        })
    }

    /// `a, b, c` up to `end`, which is eaten.
    fn parse_list(&mut self, end: &str) -> Result<Vec<Node>, JexlError> {
        let mut all = Vec::new();
        if !self.eat_symbol(end) {
            loop {
                all.push(self.parse_expression()?);
                if self.eat_symbol(end) {
                    break;
                }
                self.expect(",")?;
            }
        }
        Ok(all)
    }

    /// What follows a receiver, as many times as it does: `.method(args)`, `.0` or `[0]`, `.name`.
    fn parse_calls(&mut self, mut receiver: Node) -> Result<Node, JexlError> {
        loop {
            // A bracket after a method call is no `ArrayAccess`: `getAD()[1]` does not parse.
            let called = matches!(&receiver, Node::Call(_, method, _)
                if method != ELEMENT && !method.starts_with('.'));
            if !called && self.eat_symbol("[") {
                let index = self.parse_expression()?;
                self.expect("]")?;
                receiver = Node::Call(Box::new(receiver), ELEMENT.to_string(), vec![index]);
                continue;
            }
            if !self.eat_symbol(".") {
                return Ok(receiver);
            }
            let method = match self.peek().clone() {
                Token::Ident(name) => name,
                Token::Symbol("size") => "size".to_string(),
                Token::Number(Some(Value::Int(index))) => index.to_string(),
                // `a.0.0` is `a`, a point and the number `0.0`, which no member is.
                Token::Number(Some(Value::Float(_) | Value::Double(_))) => {
                    return Err(self.unexpected())
                }
                Token::Number(_) | Token::Str(_) => return self.unsupported("a member read"),
                _ => return Err(self.unexpected()),
            };
            self.position += 1;
            if !self.eat_symbol("(") {
                receiver = Node::Call(Box::new(receiver), format!(".{method}"), Vec::new());
                continue;
            }
            let arguments = self.parse_list(")")?;
            receiver = Node::Call(Box::new(receiver), method, arguments);
        }
    }

    /// JavaCC looks ahead before it goes into a bracket: what cannot follow one is refused where the
    /// bracket opens, but for the end of the text, which is refused at the end.
    fn begins_an_expression(&self, otherwise: JexlError) -> Result<(), JexlError> {
        const FIRST: &[&str] = &[
            "!", "-", "~", "(", "[", "{", "size", "empty", "null", "true", "false", "new",
        ];
        match self.peek() {
            Token::Symbol(symbol) if !FIRST.contains(symbol) => Err(otherwise),
            _ => Ok(()),
        }
    }

    /// Whether `: name (` comes next.
    fn names_a_function(&self) -> bool {
        let next = |ahead: usize| self.tokens.get(self.position + ahead).map(|one| &one.token);
        matches!(next(1), Some(Token::Ident(_))) && next(2) == Some(&Token::Symbol("("))
    }

    fn parse_primary(&mut self) -> Result<Node, JexlError> {
        let Placed { token, image, .. } = self.tokens[self.position].clone();
        let literal = |value| Ok(Node::Literal(value, String::new()));
        let unexpected = self.unexpected();
        if matches!(token, Token::End | Token::Bad(_)) {
            return Err(unexpected);
        }
        self.position += 1;
        match token {
            Token::Number(Some(value)) => Ok(Node::Literal(value, image)),
            Token::Number(None) => self.unsupported("a BigInteger or a BigDecimal"),
            Token::Str(value) => self.parse_calls(Node::Literal(Value::Str(value), String::new())),
            // `foo(1)` and `math:abs(1)`, which name nothing to the engine as the tools start it.
            Token::Ident(name) => match self.peek() {
                Token::Symbol("(") => {
                    Err(JexlError::Unsupported(format!("method call {name}(...)")))
                }
                Token::Symbol(":") if self.names_a_function() => {
                    self.unsupported("a function of a namespace")
                }
                _ => self.parse_calls(Node::Identifier(name)),
            },
            Token::Symbol("true") => literal(Value::Bool(true)),
            Token::Symbol("false") => literal(Value::Bool(false)),
            Token::Symbol("null") => literal(Value::Null),
            Token::Symbol("(") => {
                self.begins_an_expression(unexpected)?;
                let inner = self.parse_expression()?;
                self.expect(")")?;
                self.parse_calls(Node::Group(Box::new(inner)))
            }
            Token::Symbol("[") => {
                if !matches!(self.peek(), Token::Symbol("]")) {
                    self.begins_an_expression(unexpected)?;
                }
                let all = self.parse_list("]")?;
                self.parse_calls(Node::List(all))
            }
            Token::Symbol("size") => {
                self.expect("(")?;
                let inner = self.parse_expression()?;
                self.expect(")")?;
                Ok(Node::Size(Box::new(inner)))
            }
            Token::Symbol("empty") => {
                let opens = self.unexpected();
                if self.eat_symbol("(") {
                    self.begins_an_expression(opens)?;
                    let inner = self.parse_expression()?;
                    self.expect(")")?;
                    return Ok(Node::Empty(Box::new(inner)));
                }
                match self.peek() {
                    Token::Ident(_) | Token::Str(_) | Token::Symbol("[") => {
                        Ok(Node::Empty(Box::new(self.parse_primary()?)))
                    }
                    _ => Err(self.unexpected()),
                }
            }
            Token::Symbol("new") => self.unsupported("a constructor"),
            Token::Symbol("{") => self.unsupported("a map or a block"),
            _ => Err(unexpected),
        }
    }

    /// `Statement`: an expression up to its `;` or the end. Two of them side by side are ambiguous.
    fn parse_statement(&mut self) -> Result<Node, JexlError> {
        const STATEMENTS: &[&str] = &["if", "for", "foreach", "while", "var", "return"];
        let statement = |token: &Token| matches!(token, Token::Symbol(s) if STATEMENTS.contains(s));
        if statement(self.peek()) {
            return self.unsupported("a statement");
        }
        let node = self.parse_expression()?;
        if statement(self.peek()) {
            return self.unsupported("a statement");
        }
        if !matches!(self.peek(), Token::Symbol(";") | Token::End) {
            self.parse_expression()?;
            let last = &self.tokens[self.position - 1];
            let shown = "Ambiguous statement, missing ';' between expressions";
            return Err(parser_error(&last.image, "parsing", shown, last.column));
        }
        self.eat_symbol(";");
        Ok(node)
    }
}

/// One compiled expression.
#[derive(Debug, Clone)]
pub struct Expression {
    root: Node,
}

/// `JexlEngine.createExpression`.
pub fn create_expression(text: &str) -> Result<Expression, JexlError> {
    let mut parser = Parser {
        text,
        tokens: tokenize(text),
        position: 0,
    };
    // `ExpressionImpl` evaluates the first statement alone; the others only have to parse.
    let mut root = None;
    while *parser.peek() != Token::End {
        if !parser.eat_symbol(";") {
            let node = parser.parse_statement()?;
            root.get_or_insert(node);
        }
    }
    let root = root.unwrap_or(Node::Literal(Value::Null, String::new()));
    Ok(Expression { root })
}

/// The attributes an expression can read. `get` returns `None` where the reference returns null,
/// which is what makes an absent tag an error under `setLenient(false)` rather than a false.
///
/// The values are TYPED, because the reference's contexts are: `VariantJEXLContext` hands JEXL an
/// `Integer` for `POS`, a `Double` for `QUAL` and a `String` for an INFO attribute, and the
/// arithmetic that follows reads the class rather than the text. A context of strings agrees with
/// the reference wherever both sides of a comparison are strings and diverges as soon as one is a
/// literal: `QUAL > 50` takes `Integer.parseInt` against a `String` and raises, where a `Double`
/// on the left compares (#1142).
pub type Context = HashMap<String, Value>;

impl Expression {
    /// `Expression.evaluate`.
    pub fn evaluate(&self, context: &Context) -> Result<Value, JexlError> {
        evaluate(&self.root, context, None)
    }

    /// `Expression.evaluate` over a context that also holds objects, whose methods `methods`
    /// answers.
    pub fn evaluate_with(
        &self,
        context: &Context,
        methods: &MethodResolver,
    ) -> Result<Value, JexlError> {
        evaluate(&self.root, context, Some(methods))
    }

    /// Whether it looks `name` up: a context without the other names answers alike.
    pub fn reads(&self, name: &str) -> bool {
        self.names().contains(&name)
    }

    /// The names it looks up.
    pub fn names(&self) -> Vec<&str> {
        fn walk<'a>(node: &'a Node, names: &mut Vec<&'a str>) {
            if let Node::Identifier(name) = node {
                names.push(name);
            }
            children(node).into_iter().for_each(|one| walk(one, names));
        }
        let mut names = Vec::new();
        walk(&self.root, &mut names);
        names
    }

    /// The class and the message of what the engine throws for `error`, which evaluating over
    /// `context` gave. A `JexlException` shows the whole expression as its `Debugger` prints it and
    /// where in it the node that threw stands, so the evaluation is walked again to find it.
    pub fn thrown(
        &self,
        error: &JexlError,
        context: &Context,
        methods: Option<&MethodResolver>,
    ) -> (&'static str, String) {
        const JEXL: &str = "org.apache.commons.jexl2.JexlException";
        let node = blame(&self.root, context, methods);
        let mut wanted_operator = false;
        let (class, node, what) = match error {
            JexlError::Parse(_) => return error.thrown_by_the_parser(),
            JexlError::NumberFormat(message) => {
                return ("java.lang.NumberFormatException", message.clone())
            }
            // `visit(ASTNotNode)` catches nothing.
            JexlError::Arithmetic(message) if matches!(node, Node::Not(_)) => {
                return ("java.lang.ArithmeticException", message.clone())
            }
            JexlError::Arithmetic(message) => {
                let mut what = match node {
                    Node::Binary("/", ..) => "divide error".to_string(),
                    Node::Binary("+" | "-", ..) => "+/- error".to_string(),
                    Node::Binary(operator, ..) => format!("{operator} error"),
                    Node::Match(false, ..) => "=~ error".to_string(),
                    Node::Match(true, ..) => "!~ error".to_string(),
                    Node::Negate(_) => "arithmetic error".to_string(),
                    Node::Complement(_) => "~ error".to_string(),
                    _ => "boolean coercion error".to_string(),
                };
                if message == "jexl.null" {
                    what += " caused by null operand";
                }
                let null = |one: &Node| evaluate(one, context, None) == Ok(Value::Null);
                match node {
                    Node::Negate(inner) => (JEXL, inner.as_ref(), what),
                    Node::And(left, right) | Node::Or(left, right) => {
                        // The side whose truth was asked for in vain.
                        let failed = evaluate(left, context, None).and_then(|it| to_boolean(&it));
                        (JEXL, if failed.is_err() { &**left } else { &**right }, what)
                    }
                    Node::Binary("+" | "-", ..) if message == "jexl.null" => {
                        let mut first = node;
                        let mut chain = Vec::new();
                        while let Node::Binary("+" | "-", left, _) = first {
                            chain.push(first);
                            first = left;
                        }
                        // The second child of a sum is its first operator.
                        wanted_operator = !null(first);
                        match wanted_operator {
                            true => (JEXL, *chain.last().unwrap_or(&node), what),
                            false => (JEXL, first, what),
                        }
                    }
                    // `findNullOperand`, which the comparisons and the bitwise operators do not ask.
                    Node::Binary("*" | "/" | "%", left, right) if message == "jexl.null" => {
                        (JEXL, if null(left) { &**left } else { &**right }, what)
                    }
                    _ => (JEXL, node, what),
                }
            }
            JexlError::UndefinedVariable(name) => {
                let class = "org.apache.commons.jexl2.JexlException$Variable";
                (class, node, format!("undefined variable {name}"))
            }
            JexlError::NullReceiver(_) => {
                (JEXL, node, "attempting to call method on null".to_string())
            }
            JexlError::Invocation(what)
                if what.starts_with("size() : ") || what == ILLEGAL_ASSIGNMENT =>
            {
                (JEXL, node, what.clone())
            }
            JexlError::Invocation(_) => (JEXL, node, "method invocation error".to_string()),
            JexlError::Unsupported(message) => (JEXL, node, message.clone()),
            JexlError::Thrown(class, message) => return (class, message.clone()),
        };
        let mut shown = Shown {
            wanted: node,
            operator: wanted_operator,
            text: String::new(),
            length: 0,
            span: (0, 0),
        };
        shown.node(&self.root);
        let (start, end) = shown.span;
        (class, format!("![{start},{end}]: '{};' {what}", shown.text))
    }
}

/// What a node is made of, in the order the interpreter visits it.
fn children(node: &Node) -> Vec<&Node> {
    match node {
        Node::Literal(..) | Node::Identifier(_) => Vec::new(),
        Node::Group(one)
        | Node::Not(one)
        | Node::Negate(one)
        | Node::Complement(one)
        | Node::Empty(one)
        | Node::Size(one) => vec![one],
        Node::And(left, right)
        | Node::Or(left, right)
        | Node::Binary(_, left, right)
        | Node::Match(_, left, right, _) => vec![left, right],
        Node::Ternary(condition, yes, no) => [Some(condition), yes.as_ref(), Some(no)]
            .into_iter()
            .flatten()
            .map(Box::as_ref)
            .collect(),
        Node::List(all) => all.iter().collect(),
        Node::Call(receiver, _, arguments) => std::iter::once(receiver.as_ref())
            .chain(arguments)
            .collect(),
    }
}

/// The node that threw: the first one visited that fails while everything it asked did not.
fn blame<'a>(node: &'a Node, context: &Context, methods: Option<&MethodResolver>) -> &'a Node {
    if let Some(target) = assigned_to_no_reference(node) {
        return target;
    }
    let truth = |one: &Node| {
        evaluate(one, context, methods)
            .and_then(|value| to_boolean(&value))
            .ok()
    };
    let failed = children(node).into_iter().enumerate().find(|(index, one)| {
        let visited = match (node, index) {
            (Node::And(left, _), 1) => truth(left) == Some(true),
            (Node::Or(left, _), 1) => truth(left) == Some(false),
            // A name asked where its absence is no failure of its own.
            (Node::Ternary(..), _) if name_alone(one) => false,
            (Node::Call(..), 0) => dotted(one).is_none(),
            (Node::Ternary(condition, Some(_), _), 1) => truth(condition) == Some(true),
            (Node::Ternary(condition, _, _), 1 | 2) => truth(condition) != Some(true),
            _ => true,
        };
        visited && evaluate(one, context, methods).is_err()
    });
    match failed {
        // `1 + 2 + B` is one node there, and two of the port's.
        Some((0, inner @ Node::Binary("+" | "-", ..)))
            if matches!(node, Node::Binary("+" | "-", ..))
                && std::ptr::eq(blame(inner, context, methods), inner) =>
        {
            node
        }
        Some((_, one)) => blame(one, context, methods),
        None => node,
    }
}

/// `Debugger`: the expression as an error message prints it, and where one node stands in it.
struct Shown<'a> {
    wanted: &'a Node,
    /// Whether it is that node's operator that is wanted.
    operator: bool,
    text: String,
    /// Characters so far, as `StringBuilder.length` counts them.
    length: usize,
    span: (usize, usize),
}

impl Shown<'_> {
    fn push(&mut self, text: &str) {
        self.text.push_str(text);
        self.length += text.encode_utf16().count();
    }

    fn infix(&mut self, left: &Node, operator: &str, right: &Node) -> (usize, usize) {
        self.node(left);
        let start = self.length;
        self.push(&format!(" {operator} "));
        let end = self.length;
        self.node(right);
        (start, end)
    }

    fn all(&mut self, nodes: &[Node], between: &str) {
        for (index, one) in nodes.iter().enumerate() {
            if index > 0 {
                self.push(between);
            }
            self.node(one);
        }
    }

    fn around(&mut self, open: &str, inner: &Node, close: &str) {
        self.push(open);
        self.node(inner);
        self.push(close);
    }

    fn node(&mut self, node: &Node) {
        let mut start = self.length;
        match node {
            Node::Literal(Value::Str(text), _) => {
                self.push(&format!("'{}'", text.replace('\'', "\\'")))
            }
            Node::Literal(Value::Null, _) => self.push("null"),
            Node::Literal(Value::Bool(value), _) => self.push(&value.to_string()),
            Node::Literal(_, image) => self.push(image),
            Node::Identifier(name) => self.push(name),
            Node::Group(inner) => self.around("(", inner, ")"),
            Node::Not(inner) => self.around("!", inner, ""),
            Node::Negate(inner) | Node::Complement(inner) => {
                let sign = if matches!(node, Node::Negate(_)) {
                    "-"
                } else {
                    "~"
                };
                match **inner {
                    // The one operand `prefixChild` sees with more than one child.
                    Node::Call(..) => self.around(&format!("{sign}("), inner, ")"),
                    _ => self.around(sign, inner, ""),
                }
            }
            Node::And(left, right) => {
                self.infix(left, "&&", right);
            }
            Node::Or(left, right) => {
                self.infix(left, "||", right);
            }
            Node::Binary(operator, left, right) => {
                let place = self.infix(left, operator, right);
                if self.operator && std::ptr::eq(node, self.wanted) {
                    self.span = place;
                    return;
                }
            }
            Node::Match(negated, left, right, _) => {
                self.infix(left, if *negated { "!~" } else { "=~" }, right);
            }
            Node::Ternary(condition, yes, no) => {
                self.node(condition);
                match yes {
                    Some(yes) => {
                        self.around("? ", yes, " : ");
                    }
                    None => self.push("?:"),
                }
                self.node(no);
            }
            Node::Empty(inner) => self.around("empty(", inner, ")"),
            Node::Size(inner) => self.around("size(", inner, ")"),
            Node::List(all) => {
                self.push("[ ");
                self.all(all, ", ");
                self.push(" ]");
            }
            Node::Call(target, method, value) if method == ASSIGN => {
                self.node(target);
                self.push(" = ");
                self.all(value, "");
            }
            Node::Call(receiver, method, arguments) => {
                self.node(receiver);
                if method.starts_with('.') {
                    self.push(method);
                } else {
                    self.push(".");
                    // The method is a node of its own, after its receiver.
                    start = self.length;
                    self.push(&format!("{method}("));
                    self.all(arguments, ", ");
                    self.push(")");
                }
            }
        }
        if std::ptr::eq(node, self.wanted) {
            self.span = (start, self.length);
        }
    }
}

/// Answers what the context lacks: a chain of method calls, by the name the chain starts from, then
/// each call's method and its evaluated arguments, in order. `vc.getGenotype("A").getGQ()` arrives as
/// `"vc"` and `[("getGenotype", ["A"]), ("getGQ", [])]`, and a name by itself with an empty chain.
/// `AD.1` ends in `(".1", [])` and `vc.type` in `(".type", [])`.
pub type MethodResolver<'a> =
    dyn Fn(&str, &[(String, Vec<Value>)]) -> Result<Value, JexlError> + 'a;

fn evaluate(
    node: &Node,
    context: &Context,
    methods: Option<&MethodResolver>,
) -> Result<Value, JexlError> {
    let value = |one: &Node| evaluate(one, context, methods);
    let look_up = |name: &str| match (context.get(name), methods) {
        (Some(value), _) => Ok(value.clone()),
        (None, Some(methods)) => methods(name, &[]),
        (None, None) => Err(JexlError::UndefinedVariable(name.to_string())),
    };
    // A null where a name's absence is no failure of its own.
    let or_null = |one: &Node| match evaluate(one, context, methods) {
        Err(JexlError::UndefinedVariable(_)) => Ok(Value::Null),
        Err(JexlError::Invocation(what)) if what == NO_PROPERTY => Ok(Value::Null),
        other => other,
    };
    let truth = |one: &Node| to_boolean(&value(one)?);
    match node {
        Node::Literal(value, _) => Ok(value.clone()),
        Node::Group(inner) => value(inner),
        // Not a null: `Interpreter.visit(ASTIdentifier)` throws `JexlException.Variable` when the
        // value is null *and* `context.has(name)` is false, and `setLenient(false)` makes the
        // engine strict, so `unknownVariable` rethrows. Measured, not assumed: the golden shows
        // even `ZZ == null` throwing rather than answering true, which is the opposite of what
        // the expression reads like. An absent tag can therefore never be tested for; only
        // `empty()` on a *present* one answers.
        Node::Identifier(name) => look_up(name),
        Node::Not(inner) => Ok(Value::Bool(!truth(inner)?)),
        // `JexlArithmetic.negate`, which has no branch for a String: `-NM` is refused.
        Node::Negate(inner) => match value(inner)? {
            Value::Int(i) => Ok(Value::Int(i.wrapping_neg())),
            Value::Long(l) => Ok(Value::Long(l.wrapping_neg())),
            Value::Float(f) => Ok(Value::Float(-f)),
            Value::Double(d) => Ok(Value::Double(-d)),
            Value::Bool(b) => Ok(Value::Bool(!b)),
            other => Err(JexlError::Arithmetic(format!(
                "Object negation:({})",
                concatenated(&other)
            ))),
        },
        Node::Complement(inner) => Ok(Value::Long(!to_long(&value(inner)?)?)),
        // Short-circuiting, as the Interpreter's ASTAndNode and ASTOrNode do.
        Node::And(left, right) => Ok(Value::Bool(truth(left)? && truth(right)?)),
        Node::Or(left, right) => Ok(Value::Bool(truth(left)? || truth(right)?)),
        // A name the context lacks is a null here and nowhere else: `isTernaryProtected`.
        Node::Ternary(condition, yes, no) => {
            let value = |one: &Node| match name_alone(one) {
                true => or_null(one),
                false => value(one),
            };
            let known = value(condition)?;
            match (known != Value::Null && to_boolean(&known)?, yes) {
                (true, Some(yes)) => value(yes),
                (true, None) => Ok(known),
                (false, _) => value(no),
            }
        }
        Node::Empty(inner) => Ok(Value::Bool(match value(inner)? {
            Value::Null => true,
            Value::Str(s) => s.is_empty(),
            Value::List(all)
            | Value::Object(Object {
                items: Some(all), ..
            }) => all.is_empty(),
            _ => false,
        })),
        Node::Size(inner) => size_of(&value(inner)?),
        Node::List(all) => Ok(Value::List(
            all.iter().map(value).collect::<Result<_, _>>()?,
        )),
        Node::Match(negated, left, right, pattern) => {
            let left = value(left)?;
            Ok(Value::Bool(
                matches(&left, right, &value(right)?, pattern)? != *negated,
            ))
        }
        _ if assigned_to_no_reference(node).is_some() => {
            Err(JexlError::Invocation(ILLEGAL_ASSIGNMENT.to_string()))
        }
        Node::Call(receiver, method, arguments) => {
            let values = |arguments: &[Node]| arguments.iter().map(value).collect();
            // A chain from a name the context lacks is the resolver's, whole.
            let mut chain = vec![(method, arguments)];
            let mut root = receiver;
            while let Node::Call(receiver, method, arguments) = &**root {
                chain.push((method, arguments));
                root = receiver;
            }
            match (&**root, methods) {
                (Node::Identifier(name), Some(methods)) if !context.contains_key(name) => {
                    let chain = (chain.into_iter().rev())
                        .map(|(method, arguments)| Ok((method.clone(), values(arguments)?)))
                        .collect::<Result<Vec<_>, _>>()?;
                    return methods(name, &chain);
                }
                _ => {}
            }
            let receiver = match dotted(receiver) {
                Some(_) => or_null(receiver)?,
                None => value(receiver)?,
            };
            // `visit(ASTReference)`: while names answer nothing the next one is looked up by itself,
            // and then all of them as one name. A number is not looked up.
            if let (Value::Null, Some(step)) = (&receiver, method.strip_prefix('.')) {
                let found = match step.parse::<u32>() {
                    Ok(_) => Ok(Value::Null),
                    Err(_) => look_up(step),
                };
                return match (found, dotted(node)) {
                    (Ok(Value::Null) | Err(JexlError::UndefinedVariable(_)), Some(name)) => {
                        look_up(&name)
                    }
                    (found, _) => found,
                };
            }
            let arguments: Result<Vec<Value>, JexlError> = values(arguments);
            call(&receiver, method, &arguments?)
        }
        Node::Binary(operator, left, right) => {
            let left = value(left)?;
            let right = value(right)?;
            match *operator {
                "==" => Ok(Value::Bool(jexl_equals(&left, &right)?)),
                "!=" => Ok(Value::Bool(!jexl_equals(&left, &right)?)),
                "<" | ">" | "<=" | ">=" => Ok(Value::Bool(relational(&left, &right, operator)?)),
                "&" => Ok(Value::Long(to_long(&left)? & to_long(&right)?)),
                "|" => Ok(Value::Long(to_long(&left)? | to_long(&right)?)),
                "^" => Ok(Value::Long(to_long(&left)? ^ to_long(&right)?)),
                "+" | "-" | "*" | "/" | "%" => arithmetic(operator, &left, &right),
                other => Err(JexlError::Unsupported(format!("operator {other}"))),
            }
        }
    }
}

/// `method` of a value no context holds: the element of a list, or a text's own methods.
pub fn call(receiver: &Value, method: &str, arguments: &[Value]) -> Result<Value, JexlError> {
    let items = match receiver {
        Value::Object(object) => object.items.as_ref(),
        Value::List(all) => Some(all),
        _ => None,
    };
    let element = |index: i32| {
        let held = usize::try_from(index).ok().zip(items);
        // Beyond the end is an exception the engine makes its own.
        (held.and_then(|(index, items)| items.get(index).cloned()))
            .ok_or_else(|| JexlError::Invocation(format!("element {index}")))
    };
    let read = method == ELEMENT || method.starts_with('.');
    let index = match (method.strip_prefix('.').map(str::parse), arguments) {
        (Some(Ok(index)), _) => Some(index),
        (None, [Value::Int(index)]) if read => Some(*index),
        _ => None,
    };
    match (receiver, items, method, arguments) {
        // `sizeOf(null)`, whose exception is nobody's.
        (Value::Null, _, "size", []) => Err(JexlError::Thrown(
            "java.lang.NullPointerException",
            "Cannot invoke \"Object.getClass()\" because \"val\" is null".to_string(),
        )),
        (Value::Null, ..) => Err(JexlError::NullReceiver(method.to_string())),
        (
            Value::Bool(_) | Value::Int(_) | Value::Long(_) | Value::Float(_) | Value::Double(_),
            ..,
        ) if method == "size" && arguments.is_empty() => size_of(receiver),
        (_, Some(_), ..) if read && index.is_some() => element(index.unwrap_or_default()),
        // What has no such member has a null there.
        (..) if index.is_some() => Ok(Value::Null),
        (_, _, _, [Value::Str(name)]) if read && !is_java_property(name) => Ok(Value::Null),
        (Value::Str(text), ..) => string_method(text, method, arguments),
        (_, Some(items), "size", []) => Ok(Value::Int(items.len() as i32)),
        (_, Some(items), "isEmpty", []) => Ok(Value::Bool(items.is_empty())),
        (_, Some(items), "contains", [one]) => Ok(Value::Bool(items.contains(one))),
        (Value::Object(Object { text: Some(_), .. }), _, "toString", []) => {
            to_jexl_string(receiver).map(Value::Str)
        }
        (Value::Object(object), ..) => Err(JexlError::Unsupported(format!(
            "method call {method}(...) on a {}",
            object.class
        ))),
        _ => Err(JexlError::Unsupported(format!("method call {method}(...)"))),
    }
}

const ILLEGAL_ASSIGNMENT: &str = "illegal assignment form 0";

/// What an assignment is made to where that is no reference, which `visit(ASTAssignment)` looks at
/// before either side is evaluated.
fn assigned_to_no_reference(node: &Node) -> Option<&Node> {
    let Node::Call(target, method, _) = node else {
        return None;
    };
    let reference = match &**target {
        Node::Literal(value, _) => matches!(value, Value::Str(_)),
        Node::Call(_, inner, _) => inner != ASSIGN,
        Node::Identifier(_) | Node::Group(_) | Node::List(_) => true,
        Node::Empty(_) | Node::Size(_) => true,
        _ => false,
    };
    (method == ASSIGN && !reference).then_some(target)
}

/// The name a node is, a dotted one such as `ANN.gene` included.
fn dotted(node: &Node) -> Option<String> {
    match node {
        Node::Identifier(name) => Some(name.clone()),
        Node::Call(receiver, step, _) if step.starts_with('.') => Some(dotted(receiver)? + step),
        _ => None,
    }
}

/// Whether a node is a name, a dotted one such as `ANN.gene` included, in parentheses or not.
fn name_alone(node: &Node) -> bool {
    match node {
        Node::Group(inner) => name_alone(inner),
        _ => dotted(node).is_some(),
    }
}

/// The members Java's own texts, numbers and lists have for JEXL: `getBytes()`, `isEmpty()` and such.
pub fn is_java_property(name: &str) -> bool {
    let name = name.to_ascii_lowercase();
    ["blank", "bytes", "class", "empty", "infinite", "nan"].contains(&name.as_str())
}

/// `Interpreter.sizeOf`.
fn size_of(value: &Value) -> Result<Value, JexlError> {
    let class = match value {
        Value::Str(text) => return Ok(Value::Int(text.encode_utf16().count() as i32)),
        Value::List(all)
        | Value::Object(Object {
            items: Some(all), ..
        }) => return Ok(Value::Int(all.len() as i32)),
        Value::Object(object) => object.class,
        Value::Null => {
            return Err(JexlError::Invocation(
                "size() : argument is null".to_string(),
            ))
        }
        Value::Bool(_) => "java.lang.Boolean",
        Value::Int(_) => "java.lang.Integer",
        Value::Long(_) => "java.lang.Long",
        Value::Float(_) => "java.lang.Float",
        Value::Double(_) => "java.lang.Double",
    };
    Err(JexlError::Invocation(format!(
        "size() : unsupported type : class {class}"
    )))
}

/// `Interpreter.visit(ASTERNode)`: a text on the right is a pattern the whole left side has to
/// match, a list is searched, and anything else is compared.
fn matches(
    left: &Value,
    node: &Node,
    right: &Value,
    pattern: &OnceLock<Option<regex::Regex>>,
) -> Result<bool, JexlError> {
    match (left, right) {
        (_, Value::Null) => Err(JexlError::Unsupported("=~ with a null on its right".into())),
        (Value::Null, Value::Str(_)) => Ok(false),
        (_, Value::Str(text)) => {
            let left = to_jexl_string(left)?;
            let refused = || JexlError::Unsupported(format!("the regular expression {text}"));
            // shortcut: Java's own patterns (a lookahead, a possessive quantifier) are refused, and
            // \w, \d and \b take every alphabet; a Java regex engine when a filter needs one.
            let compile = || regex::Regex::new(&format!("^(?:{text})$")).ok();
            match node {
                Node::Literal(..) => {
                    let pattern = pattern.get_or_init(compile).as_ref().ok_or_else(refused)?;
                    Ok(pattern.is_match(&left))
                }
                _ => Ok(compile().ok_or_else(refused)?.is_match(&left)),
            }
        }
        (_, Value::List(all)) => Ok(all.contains(left)),
        (_, Value::Object(_)) => Err(JexlError::Unsupported("=~ with an object".into())),
        _ => jexl_equals(left, right),
    }
}

/// The methods of `java.lang.String` a filter has a use for.
///
/// shortcut: any other method, and a position in a text that is not ASCII, is refused by name;
/// extend this match when an expression needs one.
fn string_method(text: &str, method: &str, arguments: &[Value]) -> Result<Value, JexlError> {
    let at = |index: i32| usize::try_from(index).ok().filter(|it| *it <= text.len());
    let refused = || JexlError::Unsupported(format!("method call {method}(...) on a String"));
    if !text.is_ascii() && matches!(method, "indexOf" | "substring") {
        return Err(refused());
    }
    Ok(match (method, arguments) {
        ("length" | "size", []) => return size_of(&Value::Str(text.to_string())),
        ("isEmpty", []) => Value::Bool(text.is_empty()),
        ("toString", []) => Value::Str(text.to_string()),
        ("trim", []) => Value::Str(text.trim_matches(|c: char| c <= ' ').to_string()),
        ("toUpperCase", []) => Value::Str(text.to_uppercase()),
        ("toLowerCase", []) => Value::Str(text.to_lowercase()),
        ("equals", [other]) => Value::Bool(matches!(other, Value::Str(it) if it == text)),
        ("equalsIgnoreCase", [Value::Str(it)]) => {
            Value::Bool(it.to_lowercase() == text.to_lowercase())
        }
        ("contains", [Value::Str(it)]) => Value::Bool(text.contains(it.as_str())),
        ("startsWith", [Value::Str(it)]) => Value::Bool(text.starts_with(it.as_str())),
        ("endsWith", [Value::Str(it)]) => Value::Bool(text.ends_with(it.as_str())),
        ("indexOf", [Value::Str(it)]) => {
            Value::Int(text.find(it.as_str()).map_or(-1, |index| index as i32))
        }
        ("matches", [Value::Str(it)]) => Value::Bool(
            (regex::Regex::new(&format!("^(?:{it})$")).map_err(|_| refused())?).is_match(text),
        ),
        ("substring", [Value::Int(from)]) => {
            Value::Str(text[at(*from).ok_or_else(refused)?..].to_string())
        }
        ("substring", [Value::Int(from), Value::Int(to)]) if from <= to => {
            let (from, to) = (at(*from), at(*to));
            Value::Str(text[from.ok_or_else(refused)?..to.ok_or_else(refused)?].to_string())
        }
        _ => return Err(refused()),
    })
}

/// `JexlArithmetic.add`, `subtract`, `multiply`, `divide` and `mod`.
///
/// Two things about their shape are the behaviour rather than the implementation:
///
///  * **the branch is `isFloatingPointNumber`, not `isFloatingPoint`.** That predicate is textual
///    for a String: any attribute containing `.`, `e` or `E` sends the operation down the double
///    path, so `NM + 1` is integral for `NM=30` and floating for `NM=3.0`;
///  * **only `add` concatenates, and only from a `catch`.** The reference tries the numeric path
///    and falls back to `toString(left).concat(toString(right))` when a coercion throws
///    `NumberFormatException`. Every other operator lets that exception out. So `NM + 1` on a
///    non-numeric tag is a string, and `NM - 1` on the same tag is an error.
///
/// The integral path goes through `BigInteger`, not `long`, so it does not wrap. This port carries
/// it in `i128` and refuses beyond that rather than wrapping silently.
fn arithmetic(operator: &str, left: &Value, right: &Value) -> Result<Value, JexlError> {
    if matches!(left, Value::Null) && matches!(right, Value::Null) {
        return Err(JexlError::Arithmetic("jexl.null".into()));
    }
    let numeric = numeric_arithmetic(operator, left, right);
    match (numeric, operator) {
        (Ok(value), _) => Ok(value),
        // The `catch (NumberFormatException)` that only `add` has.
        (Err(JexlError::NumberFormat(_)), "+") => Ok(Value::Str(format!(
            "{}{}",
            to_jexl_string(left)?,
            to_jexl_string(right)?
        ))),
        // Every other operator lets the NumberFormatException out unchanged, which is why
        // `NM + 1` on a non-numeric tag is a string and `NM - 1` on the same tag is an error.
        (Err(other), _) => Err(other),
    }
}

fn numeric_arithmetic(operator: &str, left: &Value, right: &Value) -> Result<Value, JexlError> {
    if is_floating_point_number(left) || is_floating_point_number(right) {
        let lhs = to_double(left)?;
        let rhs = to_double(right)?;
        let result = match operator {
            "+" => lhs + rhs,
            "-" => lhs - rhs,
            "*" => lhs * rhs,
            "/" => {
                if rhs == 0.0 {
                    return Err(JexlError::Arithmetic("/".into()));
                }
                lhs / rhs
            }
            "%" => {
                if rhs == 0.0 {
                    return Err(JexlError::Arithmetic("%".into()));
                }
                lhs % rhs
            }
            other => return Err(JexlError::Unsupported(format!("operator {other}"))),
        };
        return Ok(Value::Double(result));
    }
    let lhs = to_big_integer(left)?;
    let rhs = to_big_integer(right)?;
    let result = match operator {
        "+" => lhs.checked_add(rhs),
        "-" => lhs.checked_sub(rhs),
        "*" => lhs.checked_mul(rhs),
        "/" => {
            if rhs == 0 {
                return Err(JexlError::Arithmetic("/".into()));
            }
            lhs.checked_div(rhs)
        }
        // `BigInteger.mod`: never negative, and a modulus that is not positive throws.
        "%" => {
            if rhs <= 0 {
                return Err(JexlError::Arithmetic(
                    "BigInteger: modulus not positive".into(),
                ));
            }
            lhs.checked_rem_euclid(rhs)
        }
        other => return Err(JexlError::Unsupported(format!("operator {other}"))),
    };
    let result = result.ok_or_else(|| {
        JexlError::Unsupported("result outside i128: BigInteger is unbounded upstream".into())
    })?;
    // `narrowBigInteger`: an Integer if it fits and neither side was a Long, else a Long, else the
    // BigInteger itself.
    let long = matches!(left, Value::Long(_)) || matches!(right, Value::Long(_));
    Ok(match i32::try_from(result) {
        Ok(narrowed) if !long => Value::Int(narrowed),
        _ => match i64::try_from(result) {
            Ok(narrowed) => Value::Long(narrowed),
            Err(_) => {
                return Err(JexlError::Unsupported(
                    "result needs a BigInteger, which this port refuses".into(),
                ))
            }
        },
    })
}

/// `JexlArithmetic.toBigInteger`.
///
/// Unlike `toLong`, this one has no inverted test: a non-NaN Double becomes `new
/// BigInteger(val.toString())`, which *throws* on anything with a decimal point, and a NaN Double
/// becomes zero. It also trims before testing for empty and then parses **untrimmed**, so a string
/// of spaces is zero while `" 1"` throws.
fn to_big_integer(value: &Value) -> Result<i128, JexlError> {
    match value {
        Value::Null => Err(JexlError::Arithmetic("jexl.null".into())),
        Value::List(_) | Value::Object(_) => Err(JexlError::Arithmetic(
            "BigInteger coercion: an object".into(),
        )),
        Value::Double(d) if d.is_nan() => Ok(0),
        Value::Double(d) => parse_big_integer(&format_double(*d)),
        Value::Float(f) => parse_big_integer(&format_float(*f)),
        Value::Int(i) => Ok(*i as i128),
        Value::Long(l) => Ok(*l as i128),
        Value::Bool(_) => Err(JexlError::Arithmetic("BigInteger coercion: Boolean".into())),
        Value::Str(s) => {
            if s.trim().is_empty() {
                Ok(0)
            } else {
                parse_big_integer(s)
            }
        }
    }
}

/// `new BigInteger(String)`: sign then digits, nothing else, and a `NumberFormatException`
/// otherwise. That exception is what `add` catches to concatenate.
fn parse_big_integer(text: &str) -> Result<i128, JexlError> {
    let bytes = text.as_bytes();
    let (start, negative) = match bytes.first() {
        Some(b'-') => (1, true),
        Some(b'+') => (1, false),
        _ => (0, false),
    };
    if start >= bytes.len() || !bytes[start..].iter().all(|b| b.is_ascii_digit()) {
        return Err(JexlError::NumberFormat(format!(
            "For input string: \"{text}\""
        )));
    }
    let magnitude: i128 = text[start..]
        .parse()
        .map_err(|_| JexlError::Unsupported(format!("{text} does not fit an i128")))?;
    Ok(if negative { -magnitude } else { magnitude })
}

/// `JexlArithmetic.isFloatingPointNumber`: a Float, a Double, or a String containing `.`, `e` or
/// `E`. Note that the String test is textual, so `"1e"` counts.
fn is_floating_point_number(value: &Value) -> bool {
    match value {
        Value::Float(_) | Value::Double(_) => true,
        Value::Str(s) => s.contains('.') || s.contains('e') || s.contains('E'),
        _ => false,
    }
}

#[cfg(test)]
mod method_call_tests {
    use super::*;

    #[test]
    fn a_chain_reaches_the_resolver_in_order() {
        let expression = create_expression("vc.getGenotype('A').getGQ() > 1").expect("parses");
        let resolver = |root: &str, chain: &[(String, Vec<Value>)]| {
            assert_eq!(root, "vc");
            assert_eq!(
                chain,
                [
                    ("getGenotype".to_string(), vec![Value::Str("A".to_string())]),
                    ("getGQ".to_string(), vec![]),
                ]
            );
            Ok(Value::Int(5))
        };
        let context = Context::new();
        assert_eq!(
            expression.evaluate_with(&context, &resolver),
            Ok(Value::Bool(true))
        );
        // Without a resolver `vc` is a name the context lacks.
        assert!(matches!(
            expression.evaluate(&context),
            Err(JexlError::NullReceiver(_))
        ));
    }
}
