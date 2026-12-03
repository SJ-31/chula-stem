#!/usr/bin/env python3

import sqlite3

import polars as pl

# Download from https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/latest/


def parse_args():
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", help="Chembl SQLITE file")
    parser.add_argument("-o", "--output", help="Parquet file output")
    args = vars(parser.parse_args())
    return args


if __name__ == "__main__":
    args = parse_args()
    query = """
    SELECT CHEMBL_ID,PREF_NAME,SYNONYMS,SYN_TYPE
        FROM MOLECULE_DICTIONARY
        INNER JOIN MOLECULE_SYNONYMS
             ON MOLECULE_DICTIONARY.MOLREGNO = MOLECULE_SYNONYMS.MOLREGNO 
    """

    df = pl.from_tuples(
        sqlite3.connect(args["input"]).execute(query).fetchall(),
        orient="row",
        schema=["CHEMBL_ID", "PREF_NAME", "SYNONYMS", "SYN_TYPE"],
    )
    df.write_parquet(args["output"])
