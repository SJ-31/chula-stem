#!/usr/bin/env ipython

from __future__ import annotations

import json
from pathlib import Path
from typing import Literal

import polars as pl
import polars.selectors as cs
import yaml
from attrs import define, field, fields


def split_intersect(
    colname: str, to_intersect: set, delim: str = "&", min: int = 1
) -> pl.Expr:
    return (
        pl.col(colname).str.split(delim).list.set_intersection(to_intersect).len()
        >= min
    )


@define
class VariantFilters:
    context: str = ""

    @classmethod
    def new(cls, spec: dict) -> VariantFilters:
        pass

    def _apply(self, df: pl.DataFrame | pl.LazyFrame):
        raise NotImplementedError()

    def apply(self, df: pl.DataFrame | pl.LazyFrame) -> pl.DataFrame | pl.LazyFrame:
        num_before = df.height if isinstance(df, pl.DataFrame) else df.collect().height
        print(f"INFO: {num_before} before filtering{self.context}")
        filtered = self._apply(df)
        num_after = (
            filtered.height
            if isinstance(filtered, pl.DataFrame)
            else filtered.collect().height
        )
        print(f"INFO: {num_after} after filtering{self.context}")
        return filtered


@define
class AnnotatedVariantFilters(VariantFilters):
    min_af: float = 0.0
    min_ad: int = 0
    ad_mode: Literal["any", "all"] = "any"
    vep_impact: set[str] = field(factory=set, converter=set)
    allow_missing_format: bool = False
    af_mode: Literal["any", "all"] = "any"
    consequence: set[str] = field(factory=set, converter=set)
    clinsig: set[str] = field(factory=set, converter=set)
    biotypes: set[str] = field(factory=set, converter=set)
    existing_variants: set[str] = field(
        factory=set,
        converter=lambda x: set(Path(x).read_text().splitlines())
        if isinstance(x, str) and Path(x).exists()
        else set(x),
    )
    hgvs: set[str] = field(factory=set)
    min_callers: int = 1

    def apply_format_fields(
        self, df: pl.LazyFrame | pl.DataFrame
    ) -> pl.LazyFrame | pl.DataFrame:
        num_before = df.height if isinstance(df, pl.DataFrame) else df.collect().height
        print(f"INFO: {num_before} before filtering on format fields{self.context}")
        exprs = []
        for prop, suffixes, num in (
            (self.af_mode, ["_AF", "_VAF"], self.min_ad),
            (self.ad_mode, ["_AD"], self.min_af),
        ):
            if isinstance(df, pl.DataFrame):
                selected = df.select(cs.ends_with(*suffixes)).columns
            else:
                selected = df.select(cs.ends_with(*suffixes)).collect().columns
            if selected:
                print(
                    f"INFO: filtering on format fields with {suffixes}, on {selected}"
                )
                if prop == "any":
                    exprs.append(pl.any_horizontal(cs.ends_with(*suffixes) > num))
                else:
                    exprs.append(pl.all_horizontal(cs.ends_with(*suffixes) > num))
            else:
                print(f"WARNING: no relevant columns to filter with {suffixes}")
        filtered = df.filter(*exprs)
        num_after = (
            filtered.height
            if isinstance(filtered, pl.DataFrame)
            else filtered.collect().height
        )
        print(f"INFO: {num_after} after filtering on format fields{self.context}")
        return filtered

    def _apply(self, df: pl.DataFrame | pl.LazyFrame) -> pl.DataFrame | pl.LazyFrame:
        cols = (
            df.columns if isinstance(df, pl.DataFrame) else df.collect_schema().names()
        )
        exprs = []
        for prop, colname in (
            (self.existing_variants, "Existing_variation"),
            (self.clinsig, "CLIN_SIG"),
            (self.consequence, "Consequence"),
        ):
            if prop and colname in cols:
                exprs.append(split_intersect(colname, prop))
        for prop, colname in (
            (self.biotypes, "BIOTYPE"),
            (self.hgvs, "HGVS"),
            (self.vep_impact, "IMPACT"),
        ):
            if prop and colname in cols:
                exprs.append(pl.col(colname).is_in(prop))
        if "NCALLERS" in cols and self.min_callers > 1:
            exprs.append(pl.col("NCALLERS") >= self.min_callers)
        return df.filter(*exprs)


@define
class CopyNumberVariantFilters(VariantFilters):
    n_genes_in_region: int = 1
    clinsig: set[str] = field(factory=set)

    def _apply(self, df: pl.DataFrame | pl.LazyFrame) -> pl.DataFrame | pl.LazyFrame:
        exprs = [
            pl.col("Genes in Region").str.split(",").list.n_unique()
            > self.n_genes_in_region
        ]
        if self.clinsig:
            exprs.append(pl.col("Classification").is_in(self.clinsig))
        filtered = df.filter(*exprs)
        return filtered


@define
class RepeatFilters(VariantFilters):
    gene_overlap: bool = True
    repeat_length: int = 0

    def _apply(self, df: pl.DataFrame | pl.LazyFrame) -> pl.DataFrame | pl.LazyFrame:
        exprs = [(pl.col("end") - pl.col("start")) > self.repeat_length]
        if self.gene_overlap:
            exprs.append(pl.col("symbol").is_not_null())
        filtered = df.filter(*exprs)
        return filtered


@define
class AllFilters:
    somatic_small: AnnotatedVariantFilters
    germline_small: AnnotatedVariantFilters
    somatic_sv: AnnotatedVariantFilters
    germline_sv: AnnotatedVariantFilters
    cnv: CopyNumberVariantFilters
    repeats: RepeatFilters

    @classmethod
    def new(cls, spec: dict | None | str) -> AllFilters:
        data = spec
        if isinstance(spec, str) and spec.endswith(".yaml"):
            with open(spec, "r") as f:
                data = yaml.safe_load(f)
        elif isinstance(spec, str) and spec.endswith(".json"):
            with open(spec, "r") as f:
                data = json.load(f)
        kws = {}
        for f in fields(AllFilters):
            name = f.name
            context = f" ({name})"
            if data and name in data:
                kws[name] = globals()[f.type](context=context, **data[name])
            else:
                kws[name] = globals()[f.type](context=context)
        return cls(**kws)
