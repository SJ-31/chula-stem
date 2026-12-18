#!/usr/bin/env python3

import json
from collections.abc import Callable
from pathlib import Path

import click
import yaml

from sarek_plus.databases import get_therapy_df
from sarek_plus.report.main import VariantCallingReport


@click.command()
@click.option("-o", "--output", required=False, help="Name of output pdf")
@click.option(
    "-c",
    "--config-file",
    required=True,
    help="Configuration in YAML or JSON format. Keys should correspond to kwargs in `VariantCallingReport`",
)
@click.option(
    "-d",
    "--tmpdir",
    required=False,
    default="./report_tmp",
    help="Path to temporary directory for report files",
)
@click.option(
    "-y",
    "--therapy-databases",
    required=False,
    help="Comma-delimited list of therapy databases to include",
    default="open_targets,civic",
)
@click.option(
    "-m",
    "--mavedb_dump",
    required=False,
    help="Path to MaveDb dump for mapping with non-relevant variants",
    default=None,
)
@click.option(
    "-u",
    "--mavedb_outdir",
    required=False,
    help="Path to store MaveDb reports",
    default=".",
)
def entry_point(
    config_file: str,
    output: str,
    tmpdir: str,
    therapy_databases: str = "open_targets,civic",
    mavedb_dump: str | None = None,
    maveb_outdir: str = ".",
) -> None:
    with open(config_file, "r") as f:
        config: dict = json.load(f) if config_file.endswith("json") else yaml.load(f)
    maveb_outdir = str(Path(maveb_outdir).absolute())
    report = VariantCallingReport(
        filename=output,
        metadata=config["metadata"],
        normal_sample=config["normal_sample"],
        tumor_sample=config["tumor_sample"],
        other_text=config["other_text"],
        tmpdir=tmpdir,
        paths=config["paths"],
        therapy_databases=therapy_databases.split(","),
        filter_confident_therapies=config.get("filter_confident_therapies", True),
        download_therapy_data=config.get("download_therapy_data", False),
        show_therapies=config.get("show_therapies", True),
        mavedb_dump=Path(mavedb_dump) if mavedb_dump else None,
        mavedb_outdir=maveb_outdir,
    )
    if report:
        report.build()
        report.merge()


@click.command()
@click.option(
    "-i", "--input-files", help="Input file with gene names", multiple=True, type=Path
)
@click.option(
    "-c",
    "--gene-col",
    default="Gene",
    show_default=True,
    help="For dataframe input, the column containing gene names",
)
@click.option(
    "-n",
    "--not-in-db",
    default="not_in_databases.txt",
    show_default=True,
    help="File to write genes that weren't found",
    type=Path,
)
@click.option(
    "-g",
    "--ignore-failed-file",
    required=False,
    help="If supplied, will ignore all genes in this file",
    type=Path,
    default=None,
)
@click.option(
    "-e",
    "--cache",
    required=True,
    help="DB file to cache data",
    type=Path,
)
@click.option(
    "-t",
    "--filter-confident",
    required=True,
    help="Keep only confident entries e.g. high annotation scores, verified by multiple submitters",
    default=None,
    is_flag=True,
)
@click.option(
    "-d",
    "--databases",
    required=True,
    help="Database to include in the lookup",
    default=None,
    multiple=True,
)
def update_gene_cache(
    input_files: list[Path],
    not_in_db: Path,
    filter_confident: bool,
    databases: str,
    cache: Path,
    ignore_failed_file: Path | None = None,
    gene_col: str = "Genes",
):
    import polars as pl

    genes: set = set()
    for path in input_files:
        path: Path
        try:
            if path.is_dir():
                continue
            if path.suffix == ".tsv":
                df = pl.read_csv(path, separator="\t", infer_schema_length=None)
                genes |= set(df[gene_col])
            elif path.suffix == ".csv":
                df = pl.read_csv(path, infer_schema_length=None)
                genes |= set(df[gene_col])
            else:
                with open(path, "r") as f:
                    genes |= set(f.read().splitlines())
        except pl.exceptions.NoDataError():
            print(f"WARNING: file {path} has no data")
            continue
    if ignore_failed_file:
        genes -= set(ignore_failed_file.read_text().splitlines())
    _ = get_therapy_df(
        genes,
        cache=cache,
        dbs=databases,
        not_in_db_file=not_in_db,
        filter_confident=filter_confident,
        lookup=True,
    )


@click.command()
@click.option(
    "-i",
    "--cnv-input",
    required=True,
    help="""CNV file input, in the format <caller>:<file_path>.
    Can be specified multiple times to merge CNV calls from multiple
    callers
    """,
    default=None,
    multiple=True,
)
@click.option(
    "-c",
    "--concordant-out",
    required=True,
    help="Output file name for concordant calls",
    default=None,
)
@click.option(
    "-d",
    "--discordant-out",
    required=True,
    help="Output file name for discordant calls",
    default=None,
)
def merge_cnv_calls(
    cnv_input: list[str], concordant_out: str, discordant_out: str
) -> None:
    import polars as pl

    from sarek_plus.report.format import (
        AscatResult,
        CNVKitResult,
        CopyNumberResult,
        FreecResult,
    )

    caller_mapping: dict[str, Callable[[], CopyNumberResult]] = {
        "ascat": AscatResult,
        "cnvkit": CNVKitResult,
        "freec": FreecResult,
        "controlfreec": FreecResult,
    }
    dfs: list[pl.DataFrame] = []
    for spec in cnv_input:
        caller, file = spec.split(":")
        if caller not in caller_mapping:
            raise ValueError(f"caller {caller} not recognized")
        cls = caller_mapping[caller]
        df = cls().read_segmental(file)
        dfs.append(df)
    if len(dfs) == 1:
        dfs[0].write_csv(concordant_out)
        dfs[0].filter(False).write_csv(discordant_out)
    else:
        concordant, discordant = CopyNumberResult.combine(dfs, add_genes=True)
        concordant.write_csv(concordant_out)
        discordant.write_csv(discordant_out)


@click.command()
@click.option("-i", "--input", required=True, help="Input file")
@click.option("-o", "--output", required=True, help="Output")
@click.option("-c", "--caller", required=True, help="Tool producing CNV calls")
@click.option(
    "-t", "--tumor_sample", required=False, help="Name of tumor sample", default=""
)
def classify_cnv_format(caller: str, input: str, output: str, tumor_sample: str):
    import polars as pl

    def dup_or_del(x):
        return "DEL" if x < 2 else "DUP"

    if caller.lower() == "cnvkit":
        df = pl.read_csv(input, separator="\t", infer_schema_length=None).select(
            ["chromosome", "start", "end", "cn"]
        )
    elif caller.lower() == "dellycnv":
        from subprocess import run

        if not tumor_sample:
            raise ValueError("Tumor sample name must be provided")
        qstring = f"bcftools query -f '%CHROM\t%POS0\t%END\t[%CN]\n' -s {tumor_sample} {input} > tmp.bed"
        run(
            qstring,
            shell=True,
        )
        df = pl.read_csv(
            "tmp.bed", separator="\t", new_columns=["chromosome", "start", "end", "cn"]
        )
        run("rm tmp.bed", shell=True)
    else:
        raise ValueError("Unknown caller provided")

    df.filter(pl.col("cn") != 2).with_columns(
        type=pl.col("cn").map_elements(dup_or_del, return_dtype=pl.String)
    ).drop("cn").write_csv(output, separator="\t", include_header=False)
