#! /usr/bin/env python
import sys
import argparse
import polars as pl
import screed
import glob
import os

LOC='/group/ctbrowngrp/2025-ccbaumler-team-tartrate/updated/mapped_reads/stats/{run}_coverage_stats.tsv'


def read_depth_txt(filename, *, exclude_ends, run, results_df):
    acc = os.path.basename(filename)[:-len('.depth.txt')]
    df = pl.read_csv(filename, separator='\t', has_header=False,
                 new_columns=('contig', 'pos', 'cov'))

    sum_df = df.group_by('contig').all().with_columns(
        # select slice [75:-75]
        (pl.col("pos").list.slice(exclude_ends, -exclude_ends).list.len()).alias("len"),
        (pl.col("cov").list.slice(exclude_ends, -exclude_ends)),
        (pl.col("cov").list.slice(exclude_ends, -exclude_ends).list.filter(pl.element() > 0)).list.len().alias("hits"),
    ).filter(
        pl.col('hits') > 0
    ).with_columns(
        pl.lit(run).alias('run'),
        # summarize: average depth across contig,
        (pl.col("cov").list.sum() / pl.col("len")).alias("depth_all"),
        # average depth across covered bases,
        (pl.col("cov").list.sum() / pl.col("hits")).alias("depth_cov"),
        # fraction of bases covered
        (pl.col("hits") / pl.col("cov").list.len()).alias("breadth"),
    ).select(
        ['run', 'contig', 'depth_all', 'depth_cov', 'breadth']
    )

    sum_df = sum_df.join(results_df, on='contig', how='left')

    #with pl.Config(tbl_rows=-1):
    #    print(sum_df.head())

    return sum_df

def main():
    p = argparse.ArgumentParser()
    p.add_argument('results_csv')
    p.add_argument('--trim-ends', type=int, default=75,
                   help='ignore mapping to this number of bases at beginning and end')
    p.add_argument('-o', '--output-csv', required=True,
                   help='save summary to this file')
    args = p.parse_args()

    results_df = pl.read_csv(args.results_csv).select(['contig', 'run', 'diagnosis', 'read_count', 'gene_name', 'organism']).unique()

    runs = list(results_df['run'].unique())
    print(f'loaded results info on {len(runs)} accessions')

    dflist = []
    for n, run in enumerate(runs):
        if n and n % 20 == 0 or 1:
            print('...', n)

        f = LOC.format(run=run)
        
        dflist.append(read_depth_txt(f, results_df=results_df, run=run,
                                     exclude_ends=args.trim_ends))

    sum_df = pl.concat(dflist)

    print(f'loaded {len(sum_df)} rows total from {len(runs)} depth files')

    sum_df.write_csv(args.output_csv)

if __name__ == '__main__':
    sys.exit(main())
