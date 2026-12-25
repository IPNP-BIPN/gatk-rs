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

//! `VariantContextUtils.match(vc, g, exp, howToTreatMissingValues)`: whether a JEXL expression holds
//! for a record, or for one of its genotypes.
//!
//! `VariantJEXLContext` and `GenotypeJEXLContext` hand the engine Java OBJECTS, and which class one
//! is decides the answer: `POS` is an `Integer`, `QUAL` a `Double`, an INFO field the `String` the
//! codec read, a flag `Boolean.TRUE`, a field with one value for each alternate an `ArrayList`. So
//! `QD > 5.0` compares and `QD > 5` stops the run, its `20.71` being no `Long`.

use std::cell::Cell;

use gatk_engine::jexl::{self, Expression, JexlError, Object, Value};
use htsjdk_vcf::allele::Allele;
use htsjdk_vcf::attributes;
use htsjdk_vcf::chromosome_counts::{called_chr_count, called_chr_count_for};
use htsjdk_vcf::genotype_type::GenotypeType;
use htsjdk_vcf::genotypes_context::GenotypeError;
use htsjdk_vcf::variant::{Genotype, Value as Attribute, VariantContext};

use crate::variant_eval_engine::{vc_type, VcType};

/// Why an expression has no answer.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Refusal {
    /// `IllegalArgumentException`: "Invalid JEXL expression detected for" its name.
    Invalid,
    /// What `JEXLMap` lets through: a cast to Boolean that fails, a text that is no number.
    Thrown {
        class: &'static str,
        message: String,
    },
    /// JEXL the port does not have.
    NotPorted(String),
}

/// The value of `expression` over `names`, `missing` standing for a null or a name nothing answers.
/// `silent` is `JexlEngine.setSilent(true)`: the engine's own exceptions are logged and make a null.
pub fn matches(
    expression: &Expression,
    names: &Names,
    missing: bool,
    silent: bool,
) -> Result<bool, Refusal> {
    let nothing = jexl::Context::new();
    let methods = |root: &str, chain: &[(String, Vec<Value>)]| names.answer(root, chain);
    let error = match expression.evaluate_with(&nothing, &methods) {
        Ok(Value::Bool(value)) => return Ok(value),
        Ok(Value::Null) | Err(JexlError::UndefinedVariable(_)) => return Ok(missing),
        Ok(other) => return Err(not_boolean(&other)),
        Err(JexlError::Unsupported(what)) => return Err(Refusal::NotPorted(what)),
        Err(JexlError::Thrown(class, message)) => return Err(Refusal::Thrown { class, message }),
        Err(error) => error,
    };
    match expression.thrown(&error, &nothing, Some(&methods)) {
        (class, _) if class.starts_with("org.apache.commons.jexl2.") => match silent {
            true => Ok(missing),
            false => Err(Refusal::Invalid),
        },
        (class, message) => Err(Refusal::Thrown { class, message }),
    }
}

/// `(Boolean) exp.evaluate(context)` where the value is something else.
fn not_boolean(value: &Value) -> Refusal {
    let class = match value {
        Value::Int(_) => "java.lang.Integer",
        Value::Long(_) => "java.lang.Long",
        Value::Float(_) => "java.lang.Float",
        Value::Double(_) => "java.lang.Double",
        Value::List(_) => return Refusal::NotPorted("an array for an answer".to_string()),
        Value::Object(object) => object.class,
        Value::Str(_) | Value::Bool(_) | Value::Null => "java.lang.String",
    };
    let modules = match class.starts_with("java.") || class.starts_with('[') {
        true => format!("{class} and java.lang.Boolean are in module java.base of loader 'bootstrap'"),
        false => format!(
            "{class} is in unnamed module of loader 'app'; java.lang.Boolean is in module java.base of loader 'bootstrap'"
        ),
    };
    Refusal::Thrown {
        class: "java.lang.ClassCastException",
        message: format!("class {class} cannot be cast to class java.lang.Boolean ({modules})"),
    }
}

/// Whether `expression` may look at the genotypes of a record, which a reader can leave unread.
pub fn reads_genotypes(expression: &Expression) -> bool {
    ["vc", "g", "homRefCount", "hetCount", "homVarCount"]
        .iter()
        .any(|name| expression.reads(name))
}

const GENOTYPES: &str = "htsjdk.variant.variantcontext.GenotypesContext";

/// `VariantJEXLContext`, and `GenotypeJEXLContext` with a genotype.
pub struct Names<'a> {
    vc: &'a VariantContext,
    genotype: Option<&'a Genotype>,
    /// `getSource()`: the name of the codec that read the record, which a tool may have set.
    source: Option<&'a str>,
    /// The class of the record's genotypes, which an error message names.
    context: &'static str,
    genotypes_read: Cell<bool>,
}

/// What one step of `vc.getGenotype('NA12878').getAD().1` is called on.
enum Held<'a> {
    Variant,
    Genotype(&'a Genotype),
    Allele(&'a Allele),
    Value(Value),
    /// `vc.genotype`: the methods of that name that take an argument, which the next name is.
    Indexed(Box<Held<'a>>, String),
}

impl<'a> Names<'a> {
    pub fn new(vc: &'a VariantContext, genotype: Option<&'a Genotype>) -> Self {
        Names {
            vc,
            genotype,
            source: Some("Unknown"),
            // `NO_GENOTYPES` of a record without samples is of the plain class.
            context: match vc.genotypes.is_empty() {
                true => GENOTYPES,
                false => "htsjdk.variant.variantcontext.LazyGenotypesContext",
            },
            genotypes_read: Cell::new(false),
        }
    }

    /// The names of a record that was made, not read: what a subset of its samples leaves.
    pub fn of_subset(vc: &'a VariantContext) -> Self {
        Names {
            context: GENOTYPES,
            ..Self::new(vc, None)
        }
    }

    /// The same names of a record from `source`, `None` being a BCF's.
    pub fn from_source(self, source: Option<&'a str>) -> Self {
        Names { source, ..self }
    }

    /// The names of one of its genotypes.
    pub fn of_genotype(&self, genotype: &'a Genotype) -> Self {
        Self::new(self.vc, Some(genotype)).from_source(self.source)
    }

    pub fn vc(&self) -> &'a VariantContext {
        self.vc
    }

    /// Whether an expression has looked at the record's genotypes, which decodes them: htsjdk then
    /// writes them anew, where untouched ones are written as the text they were read with.
    pub fn genotypes_read(&self) -> bool {
        self.genotypes_read.get()
    }

    pub fn genotypes(&self) -> Result<&'a [Genotype], GenotypeError> {
        self.genotypes_read.set(true);
        self.vc.genotypes.try_get()
    }

    fn answer(&self, root: &str, chain: &[(String, Vec<Value>)]) -> Result<Value, JexlError> {
        // `DP = 5`: neither context lets a name be set.
        if chain.iter().any(|(method, _)| method == jexl::ASSIGN) {
            return Err(JexlError::Invocation(format!("{root} set")));
        }
        let look_up = |name: &str| {
            Ok(match (name, self.genotype) {
                ("vc", _) => Held::Variant,
                ("g", Some(genotype)) => Held::Genotype(genotype),
                _ => Held::Value(self.get(name)?.unwrap_or(Value::Null)),
            })
        };
        let null = |held: &Held| matches!(held, Held::Value(Value::Null));
        // `visit(ASTReference)`. A name after a null is looked up by itself. While there are but
        // names, a null has all of them so far looked up as one, which is how `dbNSFP.score` reads
        // the INFO field of that name; and only then is a null at the end an exception.
        let mut held = Held::Value(Value::Null);
        let mut path = String::new();
        let (mut names_only, mut looked_up, mut owned) = (true, false, false);
        let steps = std::iter::once((root, None))
            .chain((chain.iter()).map(|(method, arguments)| (method.as_str(), Some(arguments))));
        let mut steps = steps.peekable();
        while let Some((method, arguments)) = steps.next() {
            // How many genotypes there are is known before they are decoded.
            if matches!(
                (&held, method),
                (Held::Variant, "getGenotypes" | ".genotypes")
            ) && arguments.is_none_or(Vec::is_empty)
            {
                let count = self.vc.genotypes.len();
                let counted = match steps.peek() {
                    Some(("size", Some(none))) if none.is_empty() => Value::Int(count as i32),
                    Some(("isEmpty", Some(none))) if none.is_empty() => Value::Bool(count == 0),
                    _ => Value::Null,
                };
                if counted != Value::Null {
                    held = Held::Value(counted);
                    steps.next();
                    names_only = false;
                    continue;
                }
            }
            let name = method
                .strip_prefix('.')
                .or(arguments.is_none().then_some(method));
            let Some(name) = name else {
                let arguments = arguments.map_or(&[][..], Vec::as_slice);
                held = match arguments {
                    // `visit(ASTNumberLiteral)` and `visit(ASTStringLiteral)` answer themselves
                    // where there is nothing to ask.
                    // shortcut: so does `[0 + 1]` here, which GATK refuses; the chain would have to
                    // say that the index was computed.
                    [index] if null(&held) && method == jexl::ELEMENT => Held::Value(index.clone()),
                    _ => self.call(&held, method, arguments)?,
                };
                names_only = false;
                continue;
            };
            let number = name.parse::<u32>().is_ok();
            // `x[0]` is one node, whose name is asked first and by itself.
            let indexed = matches!(steps.peek(), Some((next, _)) if *next == jexl::ELEMENT);
            let alone = null(&held);
            match (alone, number) {
                (true, true) => names_only &= looked_up,
                (true, false) => held = look_up(name)?,
                (false, true) => {
                    names_only = false;
                    held = self.call(&held, method, &[])?;
                }
                (false, false) => held = self.property(&held, name)?,
            }
            if indexed && !number {
                if alone && null(&held) {
                    return Err(JexlError::UndefinedVariable(name.to_string()));
                }
                names_only = false;
            }
            if !path.is_empty() {
                path.push('.');
            }
            path.push_str(name);
            if null(&held) && names_only {
                held = look_up(&path)?;
                looked_up = true;
            } else {
                owned = true;
            }
        }
        if null(&held) && names_only {
            return Err(match owned {
                true => JexlError::Invocation(jexl::NO_PROPERTY.to_string()),
                false => JexlError::UndefinedVariable(path),
            });
        }
        Ok(match held {
            Held::Variant => object("htsjdk.variant.variantcontext.VariantContext", None),
            Held::Genotype(_) => object("htsjdk.variant.variantcontext.FastGenotype", None),
            Held::Allele(allele) => allele_value(allele),
            Held::Value(value) => value,
            Held::Indexed(..) => object(
                "org.apache.commons.jexl2.introspection.UberspectImpl$IndexedContainer",
                None,
            ),
        })
    }

    /// `JexlContext.get`.
    fn get(&self, name: &str) -> Result<Option<Value>, JexlError> {
        if let Some(value) = (self.genotype).and_then(|genotype| genotype_name(genotype, name)) {
            return Ok(Some(value));
        }
        let vc = self.vc;
        Ok(Some(match name {
            "CHROM" => Value::Str(vc.contig.clone()),
            "POS" => Value::Int(vc.start as i32),
            "TYPE" => text(vc_type(vc).name()),
            "QUAL" => Value::Double(-10.0 * vc.log10_p_error),
            "ALLELES" => alleles(&vc.alleles),
            "N_ALLELES" => Value::Int(vc.alleles.len() as i32),
            "FILTER" => one_or_zero(vc.is_filtered()),
            "homRefCount" | "hetCount" | "homVarCount" => {
                let wanted = match name {
                    "homRefCount" => GenotypeType::HomRef,
                    "hetCount" => GenotypeType::Het,
                    _ => GenotypeType::HomVar,
                };
                (self.count(wanted))
                    .map_err(|error| JexlError::Thrown(error.class, error.message))?
            }
            _ => match attribute(vc, name) {
                Some(value) => object_of(value),
                None if vc.filters.iter().flatten().any(|filter| filter == name) => text("1"),
                None => return Ok(None),
            },
        }))
    }

    fn count(&self, wanted: GenotypeType) -> Result<Value, GenotypeError> {
        let genotypes = self.genotypes()?.iter();
        let of_the_type = genotypes.filter(|genotype| genotype.genotype_type() == wanted);
        Ok(Value::Int(of_the_type.count() as i32))
    }

    /// The allele an element of a list of alleles is.
    fn allele_of(&self, value: &Value) -> Option<&'a Allele> {
        match value {
            Value::Object(object) if object.class == ALLELE => {
                (self.vc.alleles.iter()).find(|allele| allele_value(allele) == *value)
            }
            _ => None,
        }
    }

    /// `x.name`: `getName()`, else `isName()`.
    fn property(&self, held: &Held<'a>, name: &str) -> Result<Held<'a>, JexlError> {
        match held {
            Held::Value(value) if self.allele_of(value).is_none() => {
                return match jexl::is_java_property(name) {
                    true => Err(JexlError::Unsupported(format!("member read .{name}"))),
                    false => Ok(Held::Value(Value::Null)),
                }
            }
            Held::Variant if name == "NO_LOG10_PERROR" => {
                return Ok(Held::Value(Value::Double(1.0)))
            }
            Held::Indexed(..) => return self.call(held, jexl::ELEMENT, &[text(name)]),
            _ => {}
        }
        let mut rest = name.chars();
        let first = rest.next().map(|first| first.to_ascii_uppercase());
        let named =
            |verb: &str| -> String { verb.chars().chain(first).chain(rest.clone()).collect() };
        for method in [named("get"), named("is")] {
            if exists(held, &method) {
                if INDEXED.split_whitespace().any(|one| one == method) {
                    let holder = match held {
                        Held::Variant => Held::Variant,
                        Held::Genotype(genotype) => Held::Genotype(genotype),
                        _ => return Err(unknown("indexed property", &method)),
                    };
                    return Ok(Held::Indexed(Box::new(holder), method));
                }
                return self.call(held, &method, &[]);
            }
        }
        // Its constants are read too.
        match name.bytes().any(|byte| byte.is_ascii_lowercase()) {
            true => Ok(Held::Value(Value::Null)),
            false => Err(JexlError::Unsupported(format!("member read .{name}"))),
        }
    }

    /// shortcut: the methods filters have a use for; any other is refused by name, so extend these
    /// two matches when an expression needs one.
    fn call(
        &self,
        held: &Held<'a>,
        method: &str,
        arguments: &[Value],
    ) -> Result<Held<'a>, JexlError> {
        if let Held::Indexed(holder, getter) = held {
            // `x.0` and `x['a']` hand the getter a number or a text; it has no method of its own but
            // `get` and `set`.
            let none = || JexlError::Invocation(format!("no method {method}"));
            let index = match (method.strip_prefix('.'), arguments) {
                (Some(number), _) => number.parse().ok().map(Value::Int),
                (None, [index]) if method == jexl::ELEMENT => Some(index.clone()),
                _ => None,
            };
            let index = match index {
                Some(index) => index,
                None if ["get", "set"].contains(&method) => {
                    return Err(unknown("indexed property", method))
                }
                None => return Err(none()),
            };
            // Of a getter's forms, the engine asks the one with a single argument.
            let taken = match getter.as_str() {
                "getGenotype" => matches!(index, Value::Str(_) | Value::Int(_)),
                "getAlternateAllele" | "getMaxPloidy" => matches!(index, Value::Int(_)),
                "getAttribute" | "getAttributeAsList" => matches!(index, Value::Str(_)),
                // Measured: of a record's two, for a text and for bases, neither answers.
                "getAllele" => {
                    matches!(holder.as_ref(), Held::Genotype(_)) && matches!(index, Value::Int(_))
                }
                "getAttributeAsInt"
                | "getAttributeAsDouble"
                | "getAttributeAsBoolean"
                | "getAttributeAsString"
                | "getAttributeAsIntList"
                | "getAttributeAsDoubleList"
                | "getAttributeAsStringList" => false,
                _ => true,
            };
            if !taken {
                return Err(none());
            }
            return self.call(holder, getter, &[index]);
        }
        if method == jexl::ELEMENT || method.starts_with('.') {
            return match held {
                Held::Value(value) => jexl::call(value, method, arguments),
                _ => Ok(Value::Null),
            }
            .map(Held::Value);
        }
        if let Held::Value(value) = held {
            if let Some(allele) = self.allele_of(value) {
                return self.call(&Held::Allele(allele), method, arguments);
            }
        }
        if !exists(held, method) {
            return Err(JexlError::Invocation(format!("no method {method}")));
        }
        let genotype = match held {
            Held::Variant => return self.variant_method(method, arguments),
            Held::Indexed(..) => return Err(unknown("indexed property", method)),
            Held::Genotype(genotype) => *genotype,
            Held::Allele(allele) => {
                return Ok(Held::Value(match (method, arguments) {
                    ("length", []) if allele.is_symbolic() => Value::Int(0),
                    ("length", []) => Value::Int(allele.len() as i32),
                    ("isReference", []) => Value::Bool(allele.is_reference()),
                    ("isNonReference", []) => Value::Bool(!allele.is_reference()),
                    ("isNoCall", []) => Value::Bool(allele.is_no_call()),
                    ("isCalled", []) => Value::Bool(!allele.is_no_call()),
                    ("isSymbolic", []) => Value::Bool(allele.is_symbolic()),
                    ("getBaseString", []) => Value::Str(allele.base_string()),
                    ("getDisplayString", []) => Value::Str(allele.display_string()),
                    _ => jexl::call(&allele_value(allele), method, arguments)?,
                }))
            }
            Held::Value(value) => {
                return jexl::call(value, method, arguments).map(Held::Value);
            }
        };
        let extended = |key: &str| genotype.get(key).map(object_of);
        Ok(Held::Value(match (method, arguments) {
            ("getAllele", [Value::Int(index)]) => {
                return element(&genotype.alleles, *index).map(Held::Allele)
            }
            ("getType", []) => object(
                "htsjdk.variant.variantcontext.GenotypeType",
                Some(genotype.genotype_type().name()),
            ),
            ("isHom", []) => Value::Bool(genotype.is_hom()),
            ("isHomRef", []) => Value::Bool(genotype.is_hom_ref()),
            ("isHet", []) => Value::Bool(genotype.is_het()),
            ("isHomVar", []) => Value::Bool(genotype.is_hom_var()),
            ("isCalled", []) => Value::Bool(genotype.is_called()),
            ("isNoCall", []) => Value::Bool(genotype.is_no_call()),
            ("isMixed", []) => Value::Bool(genotype.is_mixed()),
            ("isAvailable", []) => Value::Bool(genotype.is_available()),
            ("isPhased", []) => Value::Bool(genotype.phased),
            ("isFiltered", []) => Value::Bool(genotype.is_filtered()),
            ("getFilters", []) => genotype_filters(genotype).map_or(Value::Null, Value::Str),
            ("getSampleName", []) => Value::Str(genotype.sample_name.clone()),
            ("getGenotypeString", [] | [Value::Bool(true)]) => {
                Value::Str(genotype_string(genotype))
            }
            // The alleles as they print themselves, sorted unless the genotype is phased.
            ("getGenotypeString", [Value::Bool(false)]) if !genotype.alleles.is_empty() => {
                let mut held: Vec<&Allele> = genotype.alleles.iter().collect();
                if !genotype.phased {
                    held.sort_by_key(|one| (!one.is_reference(), one.base_string()));
                }
                let shown = |one: &&Allele| match (one.is_no_call(), one.is_reference()) {
                    (true, _) => ".".to_string(),
                    (_, reference) => one.display_string() + if reference { "*" } else { "" },
                };
                let shown: Vec<String> = held.iter().map(shown).collect();
                Value::Str(shown.join(if genotype.phased { "|" } else { "/" }))
            }
            ("countAllele", [allele @ Value::Object(Object { class: ALLELE, .. })]) => {
                let same = genotype
                    .alleles
                    .iter()
                    .filter(|one| allele_value(one) == *allele);
                Value::Int(same.count() as i32)
            }
            ("getPloidy", []) => Value::Int(genotype.ploidy() as i32),
            ("getAlleles", []) => alleles(&genotype.alleles),
            ("getGQ", []) => Value::Int(genotype.gq.unwrap_or(-1)),
            ("getDP", []) => Value::Int(genotype.dp.unwrap_or(-1)),
            ("getAD", []) => array(&genotype.ad),
            ("getPL", []) => array(&genotype.pl),
            ("hasGQ", []) => Value::Bool(genotype.gq.is_some()),
            ("hasDP", []) => Value::Bool(genotype.dp.is_some()),
            ("hasAD", []) => Value::Bool(genotype.ad.is_some()),
            ("hasPL" | "hasLikelihoods", []) => Value::Bool(genotype.pl.is_some()),
            ("hasExtendedAttribute", [Value::Str(key)]) => Value::Bool(genotype.get(key).is_some()),
            ("getExtendedAttribute", [Value::Str(key)]) => extended(key).unwrap_or(Value::Null),
            ("getExtendedAttribute", [Value::Str(key), other]) => {
                extended(key).unwrap_or_else(|| other.clone())
            }
            ("getAnyAttribute", [Value::Str(key)]) if key == "DP" => {
                Value::Int(genotype.dp.unwrap_or(-1))
            }
            ("getAnyAttribute", [Value::Str(key)])
                if !["GT", "GQ", "AD", "PL", "FT"].contains(&key.as_str()) =>
            {
                extended(key).unwrap_or(Value::Null)
            }
            _ => return Err(unknown("Genotype", method)),
        }))
    }

    fn variant_method(&self, method: &str, arguments: &[Value]) -> Result<Held<'a>, JexlError> {
        let vc = self.vc;
        let kind = || vc_type(vc);
        let is = |wanted: VcType| Value::Bool(vc_type(vc) == wanted);
        // What a method throws becomes the engine's own exception.
        let threw = |error: GenotypeError| JexlError::Invocation(error.message);
        let converted =
            |error: attributes::AttributeError| JexlError::Invocation(format!("{error:?}"));
        let alternates = vc.alleles.get(1..).unwrap_or_default();
        let simple = || {
            let [reference, alternate] = vc.alleles.as_slice() else {
                return false;
            };
            let first = |allele: &Allele| allele.base_string().bytes().next();
            kind() == VcType::Indel
                && first(reference).is_some()
                && first(reference) == first(alternate)
                && (reference.len() == 1 || alternate.len() == 1)
        };
        let lengths = || {
            let reference = vc.alleles[0].len() as i32;
            (alternates.iter()).map(move |alternate| alternate.len() as i32 - reference)
        };
        // `MAX_ALLELE_SIZE_FOR_NON_SV`.
        let structural = || kind() == VcType::Indel && lengths().any(|length| length > 150);
        let insertion = || simple() && vc.alleles[0].len() == 1;
        let deletion = || simple() && vc.alleles[1].len() == 1;
        let monomorphic = || -> Result<bool, JexlError> {
            if !vc.is_variant() {
                return Ok(true);
            }
            let genotypes = self.genotypes().map_err(threw)?;
            Ok(!genotypes.is_empty()
                && called_chr_count_for(vc, vc.reference(), &[]) == called_chr_count(vc, &[]))
        };
        Ok(Held::Value(match (method, arguments) {
            ("getGenotype", [Value::Str(sample)]) => {
                self.genotypes().map_err(threw)?;
                match vc.genotype(sample) {
                    Some(genotype) => return Ok(Held::Genotype(genotype)),
                    None => Value::Null,
                }
            }
            ("getGenotype", [Value::Int(index)]) => {
                return element(self.genotypes().map_err(threw)?, *index).map(Held::Genotype)
            }
            ("hasGenotype", [Value::Str(sample)]) => {
                self.genotypes().map_err(threw)?;
                Value::Bool(vc.genotype(sample).is_some())
            }
            ("getGenotypes", []) => {
                let one = |_: &Genotype| object("htsjdk.variant.variantcontext.FastGenotype", None);
                Value::Object(Object {
                    class: self.context,
                    text: None,
                    items: Some(self.genotypes().map_err(threw)?.iter().map(one).collect()),
                })
            }
            ("getSampleNames", []) => {
                let names = self.genotypes().map_err(threw)?.iter();
                Value::Object(Object {
                    class: "java.util.HashMap$KeySet",
                    text: None,
                    items: Some(names.map(|genotype| text(&genotype.sample_name)).collect()),
                })
            }
            // Nothing here decodes a record whole.
            ("isFullyDecoded", []) => Value::Bool(false),
            ("hasGenotypes", []) => Value::Bool(!vc.genotypes.is_empty()),
            ("getNSamples", []) => Value::Int(vc.genotypes.len() as i32),
            ("getReference", []) => return Ok(Held::Allele(vc.reference())),
            ("getAlternateAllele", [Value::Int(index)]) => {
                return element(alternates, *index).map(Held::Allele)
            }
            ("getAlleles", []) => alleles(&vc.alleles),
            // Counted only where there are several.
            ("getAltAlleleWithHighestAlleleCount", []) if alternates.len() < 2 => {
                match alternates.first() {
                    Some(alternate) => return Ok(Held::Allele(alternate)),
                    None => Value::Null,
                }
            }
            ("getAltAlleleWithHighestAlleleCount", []) => {
                self.genotypes().map_err(threw)?;
                // The first of the largest: `Stream.max` keeps the one it has when they are equal.
                let mut best: Option<(&Allele, i32)> = None;
                for alternate in alternates {
                    let count = called_chr_count_for(vc, alternate, &[]);
                    if best.is_none_or(|(_, most)| count > most) {
                        best = Some((alternate, count));
                    }
                }
                match best {
                    Some((allele, _)) => return Ok(Held::Allele(allele)),
                    None => Value::Null,
                }
            }
            ("getAlternateAlleles", []) => alleles(alternates),
            ("getNAlleles", []) => Value::Int(vc.alleles.len() as i32),
            ("isBiallelic", []) => Value::Bool(vc.alleles.len() == 2),
            ("getType", []) => object(
                "htsjdk.variant.variantcontext.VariantContext$Type",
                Some(kind().name()),
            ),
            ("isSNP", []) => is(VcType::Snp),
            ("isMNP", []) => is(VcType::Mnp),
            ("isIndel", []) => is(VcType::Indel),
            ("isSymbolic", []) => is(VcType::Symbolic),
            ("isMixed", []) => is(VcType::Mixed),
            ("isVariant", []) => Value::Bool(vc.is_variant()),
            ("isPointEvent", []) => Value::Bool(kind() == VcType::Snp || !vc.is_variant()),
            ("isSimpleIndel", []) => Value::Bool(simple()),
            ("isSimpleInsertion", []) => Value::Bool(insertion()),
            ("isSimpleDeletion", []) => Value::Bool(deletion()),
            ("isComplexIndel", []) => {
                Value::Bool(kind() == VcType::Indel && !insertion() && !deletion())
            }
            ("isStructuralIndel", []) => Value::Bool(structural()),
            ("isSymbolicOrSV", []) => Value::Bool(kind() == VcType::Symbolic || structural()),
            ("getIndelLengths", []) => match kind() {
                VcType::Indel | VcType::Mixed => array_list(lengths().map(Value::Int).collect()),
                _ => Value::Null,
            },
            ("getLengthOnReference", []) => Value::Int((vc.stop - vc.start + 1) as i32),
            ("isPolymorphicInSamples", []) => Value::Bool(!monomorphic()?),
            ("isMonomorphicInSamples", []) => Value::Bool(monomorphic()?),
            ("getHomRefCount", []) => self.count(GenotypeType::HomRef).map_err(threw)?,
            ("getHetCount", []) => self.count(GenotypeType::Het).map_err(threw)?,
            ("getHomVarCount", []) => self.count(GenotypeType::HomVar).map_err(threw)?,
            ("getNoCallCount", []) => self.count(GenotypeType::NoCall).map_err(threw)?,
            ("getMixedCount", []) => self.count(GenotypeType::Mixed).map_err(threw)?,
            ("getCalledChrCount", []) => {
                self.genotypes().map_err(threw)?;
                Value::Int(called_chr_count(vc, &[]))
            }
            ("getMaxPloidy", [Value::Int(default)]) => {
                self.genotypes().map_err(threw)?;
                Value::Int(vc.max_ploidy((*default).max(0) as usize) as i32)
            }
            ("isFiltered", []) => Value::Bool(vc.is_filtered()),
            ("isNotFiltered", []) => Value::Bool(!vc.is_filtered()),
            // Its text is in the order of a hash.
            ("getFilters", []) => Value::Object(Object {
                class: if vc.filters.is_some() {
                    "java.util.Collections$UnmodifiableSet"
                } else {
                    "java.util.Collections$EmptySet"
                },
                text: None,
                items: Some(
                    (vc.filters.iter().flatten())
                        .map(|name| text(name))
                        .collect(),
                ),
            }),
            ("filtersWereApplied", []) => Value::Bool(vc.filters_were_applied()),
            ("getSource", []) => self.source.map_or(Value::Null, text),
            ("getContig" | "getChr", []) => Value::Str(vc.contig.clone()),
            ("getStart", []) => Value::Int(vc.start as i32),
            ("getEnd", []) => Value::Int(vc.stop as i32),
            ("getID", []) => Value::Str(vc.id.clone()),
            ("hasID", []) => Value::Bool(vc.id != "."),
            ("hasLog10PError", []) => Value::Bool(vc.has_log10_p_error()),
            ("getLog10PError", []) => Value::Double(vc.log10_p_error),
            ("getPhredScaledQual", []) => Value::Double(vc.phred_scaled_qual()),
            ("hasAttribute", [Value::Str(key)]) => Value::Bool(attribute(vc, key).is_some()),
            ("getAttribute", [Value::Str(key)]) => {
                attribute(vc, key).map_or(Value::Null, object_of)
            }
            ("getAttributeAsList", [Value::Str(key)]) => match attribute(vc, key).map(object_of) {
                None => array_list(Vec::new()),
                Some(list @ (Value::List(_) | Value::Object(Object { items: Some(_), .. }))) => {
                    list
                }
                Some(one) => array_list(vec![one]),
            },
            ("getAllele", [Value::Str(bases)]) => {
                match vc
                    .alleles
                    .iter()
                    .find(|allele| allele.display_string() == *bases)
                {
                    Some(allele) => return Ok(Held::Allele(allele)),
                    None => Value::Null,
                }
            }
            ("getAttribute", [Value::Str(key), other]) => {
                attribute(vc, key).map_or_else(|| other.clone(), object_of)
            }
            ("getAttributeAsString", [Value::Str(key), Value::Str(other)]) => {
                match attribute(vc, key) {
                    // `String.valueOf` of a number the port does not print here.
                    Some(Attribute::Double(_) | Attribute::List(_)) => {
                        return Err(unknown("number or a list of a VariantContext", method))
                    }
                    held => Value::Str(attributes::as_string(held, other)),
                }
            }
            ("getAttributeAsInt", [Value::Str(key), Value::Int(other)]) => {
                Value::Int(attributes::as_int(attribute(vc, key), *other).map_err(converted)?)
            }
            ("getAttributeAsDouble", [Value::Str(key), other]) => {
                let other = match other {
                    Value::Int(other) => f64::from(*other),
                    Value::Float(other) => f64::from(*other),
                    Value::Double(other) => *other,
                    _ => return Err(JexlError::Invocation(format!("no method {method}"))),
                };
                let value = attributes::as_double(attribute(vc, key), other);
                Value::Double(value.map_err(converted)?)
            }
            ("getAttributeAsBoolean", [Value::Str(key), Value::Bool(other)]) => {
                let value = attributes::as_boolean(attribute(vc, key), *other);
                Value::Bool(value.map_err(converted)?)
            }
            // No such method for a default of another class.
            (
                "getAttributeAsInt" | "getAttributeAsBoolean" | "getAttributeAsString",
                [Value::Str(_), Value::Double(_) | Value::Str(_) | Value::Bool(_) | Value::Int(_)],
            ) => return Err(JexlError::Invocation(format!("no method {method}"))),
            // A whole `Float` would be made an `Integer` first.
            ("getAttributeAsInt", [Value::Str(_), Value::Float(other)]) if other.fract() != 0.0 => {
                return Err(JexlError::Invocation(format!("no method {method}")))
            }
            _ => return Err(unknown("VariantContext", method)),
        }))
    }
}

/// `GenotypeJEXLContext.get` without what it leaves to the record: the fixed names, then
/// `getAnyAttribute`, then a name that stands anywhere in the text of the filters.
fn genotype_name(genotype: &Genotype, name: &str) -> Option<Value> {
    let list = |values: &Option<Vec<i32>>| {
        let items = values.as_ref()?.iter().map(|value| Value::Int(*value));
        Some(array_list(items.collect()))
    };
    let fixed = match name {
        "GT" => Value::Str(genotype_string(genotype)),
        "isHom" => one_or_zero(genotype.is_hom()),
        "isHomRef" => one_or_zero(genotype.is_hom_ref()),
        "isHet" => one_or_zero(genotype.is_het()),
        "isHomVar" => one_or_zero(genotype.is_hom_var()),
        "isCalled" => one_or_zero(genotype.is_called()),
        "isNoCall" => one_or_zero(genotype.is_no_call()),
        "isMixed" => one_or_zero(genotype.is_mixed()),
        "isAvailable" => one_or_zero(genotype.is_available()),
        "isPassFT" => one_or_zero(!genotype.is_filtered()),
        "FT" => Value::Str(genotype_filters(genotype).unwrap_or_else(|| "PASS".to_string())),
        "GQ" => Value::Int(genotype.gq.unwrap_or(-1)),
        _ => {
            let held = match name {
                "AD" => list(&genotype.ad),
                "PL" => list(&genotype.pl),
                "DP" => genotype.dp.map(Value::Int),
                _ => genotype.get(name).map(object_of),
            };
            return held.or_else(|| {
                let filters = genotype_filters(genotype)?;
                filters.contains(name).then(|| text("1"))
            });
        }
    };
    Some(fixed)
}

/// `getFilters()`: `GenotypeBuilder.filters(List)` sorts the names before joining them, where
/// htsjdk-rs keeps the order the field was written in.
fn genotype_filters(genotype: &Genotype) -> Option<String> {
    let filters = (genotype.filters.as_ref()).filter(|_| genotype.is_filtered())?;
    let mut names: Vec<&str> = filters.split(';').collect();
    names.sort_unstable();
    Some(names.join(";"))
}

fn genotype_string(genotype: &Genotype) -> String {
    if genotype.alleles.is_empty() {
        return "NA".to_string();
    }
    let bases: Vec<String> = genotype.alleles.iter().map(Allele::base_string).collect();
    bases.join(if genotype.phased { "|" } else { "/" })
}

fn attribute<'a>(vc: &'a VariantContext, name: &str) -> Option<&'a Attribute> {
    let held = vc.attributes.iter().find(|(key, _)| key == name);
    held.map(|(_, value)| value)
}

fn text(text: &str) -> Value {
    Value::Str(text.to_string())
}

fn one_or_zero(value: bool) -> Value {
    text(if value { "1" } else { "0" })
}

fn object(class: &'static str, text: Option<&str>) -> Value {
    Value::Object(Object {
        class,
        text: text.map(str::to_string),
        items: None,
    })
}

/// An attribute as the object the record's map holds.
fn object_of(value: &Attribute) -> Value {
    match value {
        Attribute::Missing => text("."),
        Attribute::Int(value) => Value::Int(*value as i32),
        Attribute::Double(value) => Value::Double(*value),
        Attribute::Bool(value) => Value::Bool(*value),
        Attribute::Str(value) => Value::Str(value.clone()),
        Attribute::List(values) => array_list(values.iter().map(object_of).collect()),
    }
}

/// `AbstractCollection.toString`, over the texts of what the list holds.
fn array_list(items: Vec<Value>) -> Value {
    let texts: Result<Vec<String>, JexlError> = items.iter().map(jexl::to_jexl_string).collect();
    Value::Object(Object {
        class: "java.util.ArrayList",
        text: texts.ok().map(|texts| format!("[{}]", texts.join(", "))),
        items: Some(items),
    })
}

/// An `int[]`, whose text is its identity.
fn array(values: &Option<Vec<i32>>) -> Value {
    values.as_ref().map_or(Value::Null, |values| {
        Value::Object(Object {
            class: "[I",
            text: None,
            items: Some(values.iter().map(|value| Value::Int(*value)).collect()),
        })
    })
}

const ALLELE: &str = "htsjdk.variant.variantcontext.SimpleAllele";

/// `Allele.toString()`: a reference allele has a star.
fn allele_value(allele: &Allele) -> Value {
    let star = if allele.is_reference() { "*" } else { "" };
    object(ALLELE, Some(&format!("{}{star}", allele.display_string())))
}

fn alleles(alleles: &[Allele]) -> Value {
    array_list(alleles.iter().map(allele_value).collect())
}

fn element<T>(all: &[T], index: i32) -> Result<&T, JexlError> {
    (usize::try_from(index).ok().and_then(|index| all.get(index)))
        .ok_or_else(|| JexlError::Invocation(format!("element {index}")))
}

/// The public methods of `VariantContext`, `Genotype` and `Allele`: a call of any other is the
/// engine's exception, where one of these that is not above is the port's refusal.
const VARIANT_METHODS: &str = "calcVCFGenotypeKeys emptyID extraStrictValidation \
    filtersWereApplied fullyDecode getAllele getAlleleIndex getAlleleIndices getAlleles \
    getAltAlleleWithHighestAlleleCount getAlternateAllele getAlternateAlleles getAttribute \
    getAttributeAsBoolean getAttributeAsDouble getAttributeAsDoubleList getAttributeAsInt \
    getAttributeAsIntList getAttributeAsList getAttributeAsString getAttributeAsStringList \
    getAttributes getCalledChrCount getCommonInfo getContig getEnd getFilters getFiltersMaybeNull \
    getGLIndecesOfAlternateAllele getGLIndicesOfAlternateAllele getGenotype getGenotypes \
    getGenotypesOrderedBy getGenotypesOrderedByName getHetCount getHomRefCount getHomVarCount \
    getID getIndelLengths getLog10PError getMaxPloidy getMixedCount getNAlleles getNSamples \
    getNoCallCount getPhredScaledQual getReference getSampleNames getSampleNamesOrderedByName \
    getSource getStart getStructuralVariantType getType hasAllele hasAlternateAllele hasAttribute \
    hasGenotype hasGenotypes hasID hasLog10PError hasSameAllelesAs hasSameAlternateAllelesAs \
    hasSymbolicAlleles isBiallelic isComplexIndel isFiltered isFullyDecoded isIndel isMNP isMixed \
    isMonomorphicInSamples isNotFiltered isPointEvent isPolymorphicInSamples isReferenceBlock \
    isSNP isSimpleDeletion isSimpleIndel isSimpleInsertion isStructuralIndel isSymbolic \
    isSymbolicOrSV isVariant subContextFromSample subContextFromSamples toStringDecodeGenotypes \
    toStringWithoutGenotypes validateAlternateAlleles validateChromosomeCounts validateRSIDs \
    validateReferenceBases getLengthOnReference contigsMatch overlaps withinDistanceOf contains getChr";
const GENOTYPE_METHODS: &str = "compareTo countAllele getAD getAllele getAlleles getAnyAttribute \
    getAttributeAsDouble getAttributeAsInt getAttributeAsString getDP getExtendedAttribute \
    getExtendedAttributes getFilters getGQ getGenotypeString getLikelihoods getLikelihoodsString \
    getLog10PError getPL getPhredScaledQual getPloidy getSampleName getType hasAD hasAltAllele \
    hasAnyAttribute hasDP hasExtendedAttribute hasGQ hasLikelihoods hasLog10PError hasPL \
    hasRefAllele isAvailable isCalled isFiltered isHet isHetNonRef isHom isHomRef isHomVar \
    isMixed isNoCall isNonInformative isPhased sameGenotype toBriefString";
const ALLELE_METHODS: &str = "basesMatch compareTo getBaseString getBases getDisplayBases \
    getDisplayString isBreakpoint isCalled isNoCall isNonRefAllele isNonReference isPrefixOf \
    isReference isSingleBreakend isSymbolic length";
/// Those of them that have no form without an argument: `vc.genotype` is what `.A` then asks.
const INDEXED: &str =
    "getAllele getAlleleIndex getAlleleIndices getAlternateAllele getAnyAttribute \
    getAttribute getAttributeAsBoolean getAttributeAsDouble getAttributeAsDoubleList \
    getAttributeAsInt getAttributeAsIntList getAttributeAsList getAttributeAsString \
    getAttributeAsStringList getExtendedAttribute getGLIndecesOfAlternateAllele \
    getGLIndicesOfAlternateAllele getGenotype getGenotypesOrderedBy getMaxPloidy";
const OBJECT_METHODS: &str = "equals getClass hashCode notify notifyAll toString wait";

/// Whether `held` has a method of this name, or could: a value of java.util's is asked itself.
fn exists(held: &Held, method: &str) -> bool {
    let of_the_class = match held {
        Held::Variant => VARIANT_METHODS,
        Held::Genotype(_) => GENOTYPE_METHODS,
        Held::Allele(_) => ALLELE_METHODS,
        Held::Value(_) | Held::Indexed(..) => return true,
    };
    let mut names = (of_the_class.split_whitespace()).chain(OBJECT_METHODS.split_whitespace());
    names.any(|name| name == method)
}

fn unknown(what: &str, method: &str) -> JexlError {
    JexlError::Unsupported(format!("method call {method}(...) on a {what}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A record of two samples: `A`, called `0/1` with its depths, and `B`, filtered and half called.
    fn record() -> VariantContext {
        let allele = |text, reference| Allele::from_str(text, reference).expect("an allele");
        let (reference, alternate) = (allele("A", true), allele("AT", false));
        let mut one = Genotype::new("A", vec![reference.clone(), alternate.clone()]);
        (one.gq, one.dp, one.ad) = (Some(30), Some(12), Some(vec![5, 7]));
        let mut other = Genotype::new("B", vec![Allele::no_call(), alternate.clone()]);
        other.filters = Some("lowGQ;badDP".to_string());
        let mut vc = VariantContext::new("chr1", 100, vec![reference, alternate]);
        vc.genotypes = vec![one, other].into();
        vc.filters = Some(vec!["old".to_string()]);
        vc.attributes = vec![
            ("QD".to_string(), Attribute::Str("20.71".to_string())),
            ("DB".to_string(), Attribute::Bool(true)),
            (
                "AF".to_string(),
                Attribute::List(vec![Attribute::Str("0.5".to_string())]),
            ),
        ];
        vc
    }

    fn answer(text: &str, sample: Option<usize>, silent: bool) -> Result<bool, Refusal> {
        let vc = record();
        let names = Names::new(&vc, sample.map(|index| &vc.genotypes[index]));
        let expression = jexl::create_expression(text).expect("parses");
        matches(&expression, &names, false, silent)
    }

    #[test]
    fn a_record_answers_as_htsjdk_s_context_does() {
        for text in [
            "QD > 5.0 and DB",
            "old == 1 && hetCount == 1",
            "TYPE == 'INDEL' and vc.isSimpleInsertion()",
            "vc.type == 'INDEL'",
            "vc.getGenotype('A').getAD().1 > 6",
            "vc.getGenotype('A').getAD().0 == 5",
            "vc.alleles[1].length() == 2",
            "vc.getGenotype('B').isMixed() and vc.getGenotype('B').isFiltered()",
            "vc.getReference().length() == 1",
            "AF.0 > 0.4",
            "size(ALLELES) == 2",
            "vc.genotype.A.isHet() and vc.genotype.0.isHet() and vc.genotype['A'].DP == 12",
            "vc.alternateAllele.0.length() == 2",
            "vc.attribute.QD > 5.0",
            "vc.getSource() == 'Unknown' and vc.source == 'Unknown'",
        ] {
            assert_eq!(answer(text, None, false), Ok(true), "{text}");
        }
        // A property no getter has is null after an element, where after a name it is refused.
        assert_eq!(answer("vc.genotype['A'].dp == 12", None, false), Ok(false));
        assert!(answer("vc.genotype.A.dp > 5", None, false).is_err());
        assert!(answer("vc.genotype.Z == null", None, false).is_err());
        // The genotype's names come first, and a filter's name is any part of their text.
        for (text, sample) in [
            ("isHet == 1 and GQ > 20 and DP == 12", 0),
            ("GQ == -1 and low == 1", 1),
        ] {
            assert_eq!(answer(text, Some(sample), false), Ok(true), "{text}");
        }
    }

    #[test]
    fn what_is_no_boolean_or_no_number_stops_the_run() {
        let class = |text| match answer(text, None, true) {
            Err(Refusal::Thrown { class, .. }) => class,
            other => panic!("{text}: {other:?}"),
        };
        assert_eq!(class("QD"), "java.lang.ClassCastException");
        assert_eq!(class("QD > 5"), "java.lang.NumberFormatException");
        // What the engine itself refuses is a false once it is silent.
        for text in [
            "vc.getGenotype('Z').isHet()",
            "QD / 0 > 1",
            "AF > 1",
            "QD.gene == 'X'",
            "QD > 1 = 5",
        ] {
            assert_eq!(answer(text, None, true), Ok(false), "{text}");
            assert_eq!(answer(text, None, false), Err(Refusal::Invalid), "{text}");
        }
        for text in ["ZZ > 1", "ANN.gene == 'X'"] {
            assert_eq!(answer(text, None, false), Ok(false), "{text}");
        }
    }

    #[test]
    fn genotypes_are_looked_at_only_when_asked_for() {
        let vc = record();
        for (text, looks) in [
            ("QD > 5.0", false),
            ("vc.isSNP()", false),
            ("vc.getGenotypes().size() == 1", false),
            (
                "vc.getAltAlleleWithHighestAlleleCount().length() == 1",
                false,
            ),
            ("vc.getGenotypes().contains('Z')", true),
            ("hetCount == 1", true),
        ] {
            let names = Names::new(&vc, None);
            let expression = jexl::create_expression(text).expect("parses");
            assert!(matches(&expression, &names, false, false).is_ok(), "{text}");
            assert_eq!(names.genotypes_read(), looks, "{text}");
        }
    }
}
