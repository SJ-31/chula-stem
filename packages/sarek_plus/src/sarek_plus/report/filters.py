#!/usr/bin/env ipython

from __future__ import annotations

from typing import Literal

import polars as pl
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
    @classmethod
    def new(cls, spec: dict) -> VariantFilters:
        pass

    def validate(self, df: pl.DataFrame) -> pl.DataFrame:
        print("WARNING: validate not implemented")
        return df


@define
class SmallVariantFilters(VariantFilters):
    af: float = 0.0
    vrs: int = 0
    vrs_mode: Literal["any", "all"] = "any"
    af_mode: Literal["any", "all"] = "any"
    consequence: list[str] = field(factory=list)
    hgvs: list[str] = field(factory=list)

    def validate_format_fields(
        self, df: pl.LazyFrame | pl.DataFrame
    ) -> pl.LazyFrame | pl.DataFrame:
        pass

    def validate(self, df: pl.DataFrame) -> pl.DataFrame:
        return df  # BUG: temporary
        return df.filter(pl.col("VAF") >= self.af, pl.col("VRS"))


@define
class CopyNumberVariantFilters(VariantFilters):
    n_genes_in_region: int = 1
    clinvar: set[str] = field(factory=set)

    def validate(self, df: pl.DataFrame | pl.LazyFrame) -> pl.DataFrame | pl.LazyFrame:
        exprs = [
            pl.col("All protein coding genes").str.split(",").list.n_unique()
            > self.n_genes_in_region
        ]
        if self.clinvar:
            exprs.append(pl.col("Classification").is_in(self.clinvar))
        return df.filter(*exprs)


@define
class RepeatFilters(VariantFilters):
    gene_overlap: bool = True
    repeat_length: int = 0

    def validate(self, df: pl.DataFrame | pl.LazyFrame) -> pl.DataFrame | pl.LazyFrame:
        exprs = [(pl.col("end") - pl.col("start")) > self.repeat_length]
        if self.gene_overlap:
            exprs.append(pl.col("symbol").is_not_null())
        return df.filter(*exprs)


@define
class StructuralVariantFilters(VariantFilters):
    consequence: list[str] = field(factory=list)


@define
class AllFilters:
    somatic_small: SmallVariantFilters
    germline_small: SmallVariantFilters
    somatic_sv: StructuralVariantFilters
    germline_sv: StructuralVariantFilters
    cnv: CopyNumberVariantFilters
    repeats: RepeatFilters

    @classmethod
    def new(cls, spec: dict | None) -> AllFilters:
        kws = {}
        fieldnames = (
            "somatic_small",
            "germline_small",
            "somatic_sv",
            "germline_sv",
            "cnv",
        )
        for f in fields(AllFilters):
            name = f.name
            if name not in fieldnames:
                continue
            if spec and name in spec:
                kws[name] = globals()[f.type](**spec[name])
            else:
                kws[name] = globals()[f.type]()
        return cls(**kws)
