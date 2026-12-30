#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
@Time    : 2019/5/24 9:55

@Author  : xuh

@Fixbug:
1.empty annovar result [2021-02-01]
"""
import os, sys
import pandas as pd


def annovar_ret(fi):
    bn = os.path.basename(fi).upper()
    suf = os.path.splitext(fi)[1]

    if (suf == '.exonic_variant_function') and ('SNP' in bn):
        idx = {'synonymous SNV',
               'nonsynonymous SNV',
               'stopgain',
               'stoploss',
               'unknown'}
        try:
            df = pd.read_csv(fi, sep='\t', header=None)
            g = df.groupby(df[1])

            ret = pd.DataFrame(g.size(), idx)
            ret.fillna(0, inplace=True)
            ret.loc['exonic total'] = ret.apply(lambda x: x.sum())
            ret = ret.reindex(['exonic total',
                               'synonymous SNV',
                               'nonsynonymous SNV',
                               'stopgain',
                               'stoploss',
                               'unknown'])
            return ret
        except:
            return pd.DataFrame([{
                   'exonic total':0.0,
                   'synonymous SNV':0.0,
                   'nonsynonymous SNV':0.0,
                   'stopgain':0.0,
                   'stoploss':0.0,
                   'unknown':0.0,
                   }]).T

    elif (suf == '.variant_function') and ('SNP' in bn):
        idx = {'splicing',
               'ncRNA_exonic',
               'ncRNA_splicing',
               'ncRNA_exonic;splicing',
               'ncRNA_intronic',
               'intronic',
               'intergenic',
               'UTR5', 'UTR3',
               'UTR5;UTR3',
               'upstream',
               'downstream',
               'upstream;downstream'}

        try:
            df = pd.read_csv(fi, sep='\t', header=None)
            g = df.groupby(df[0])

            ret = pd.DataFrame(g.size(), idx)
            ret.fillna(0, inplace=True)

            def count_ncRNA(s):
                num = 0
                for i in s.index:
                    if 'ncRNA' in i:
                        num += s[i]
                return num

            ret.loc['ncRNA total'] = ret.apply(lambda x: count_ncRNA(x))

            ret = ret.reindex(
                ['splicing',
                 'ncRNA total',
                 'ncRNA_exonic',
                 'ncRNA_splicing',
                 'ncRNA_exonic;splicing',
                 'ncRNA_intronic',
                 'intronic',
                 'intergenic',
                 'UTR5',
                 'UTR3',
                 'UTR5;UTR3',
                 'upstream',
                 'downstream',
                 'upstream;downstream'])
            return ret
        except:
            return pd.DataFrame([{
                 'splicing':0.0,
                 'ncRNA total':0.0,
                 'ncRNA_exonic':0.0,
                 'ncRNA_splicing':0.0,
                 'ncRNA_exonic;splicing':0.0,
                 'ncRNA_intronic':0.0,
                 'intronic':0.0,
                 'intergenic':0.0,
                 'UTR5':0.0,
                 'UTR3':0.0,
                 'UTR5;UTR3':0.0,
                 'upstream':0.0,
                 'downstream':0.0,
                 'upstream;downstream':0.0,
                   }]).T    


    elif (suf == '.exonic_variant_function') and ('INDEL' in bn):
        idx = {'frameshift deletion',
               'frameshift insertion',
               'nonframeshift deletion',
               'nonframeshift insertion',
               'nonframeshift substitution',
               'stopgain',
               'stoploss',
               'unknown'}
        try:
            df = pd.read_csv(fi, sep='\t', header=None)
            g = df.groupby(df[1])

            ret = pd.DataFrame(g.size(), idx)
            ret.fillna(0, inplace=True)
            ret.loc['exonic total'] = ret.apply(lambda x: x.sum())
            ret = ret.reindex(['exonic total',
                               'frameshift deletion',
                               'frameshift insertion',
                               'nonframeshift deletion',
                               'nonframeshift insertion',
                               'nonframeshift substitution',
                               'stopgain',
                               'stoploss',
                               'unknown'])
            return ret
        except:
            return pd.DataFrame([{
                   'exonic total' : 0.0,
                   'frameshift deletion' : 0.0,
                   'frameshift insertion' : 0.0,
                   'nonframeshift deletion' : 0.0,
                   'nonframeshift insertion' : 0.0,
                   'nonframeshift substitution' : 0.0,
                   'stopgain' : 0.0,
                   'stoploss' : 0.0,
                   'unknown' : 0.0,
                   }]).T


    elif (suf == '.variant_function') and ('INDEL' in bn):
        idx = {'splicing',
               'ncRNA_exonic',
               'ncRNA_exonic;splicing',
               'ncRNA_splicing',
               'ncRNA_intronic',
               'ncRNA_UTR5',
               'intronic',
               'intergenic',
               'UTR5',
               'UTR3',
               'UTR5;UTR3',
               'upstream',
               'downstream',
               'upstream;downstream'}

        try:
            df = pd.read_csv(fi, sep='\t', header=None)
            g = df.groupby(df[0])

            ret = pd.DataFrame(g.size(), idx)
            ret.fillna(0, inplace=True)

            def count_ncRNA(s):
                num = 0
                for i in s.index:
                    if 'ncRNA' in i:
                        num += s[i]
                return num

            ret.loc['ncRNA total'] = ret.apply(lambda x: count_ncRNA(x))
            ret = ret.reindex(
                ['splicing',
                 'ncRNA total',
                 'ncRNA_exonic',
                 'ncRNA_exonic;splicing',
                 'ncRNA_splicing',
                 'ncRNA_intronic',
                 'ncRNA_UTR5',
                 'intronic',
                 'intergenic',
                 'UTR5',
                 'UTR3',
                 'UTR5;UTR3',
                 'upstream',
                 'downstream',
                 'upstream;downstream'])
            return ret
        except:
            return pd.DataFrame([{
                 'splicing':0.0,
                 'ncRNA total':0.0,
                 'ncRNA_exonic':0.0,
                 'ncRNA_exonic;splicing':0.0,
                 'ncRNA_splicing':0.0,
                 'ncRNA_intronic':0.0,
                 'ncRNA_UTR5':0.0,
                 'intronic':0.0,
                 'intergenic':0.0,
                 'UTR5':0.0,
                 'UTR3':0.0,
                 'UTR5;UTR3':0.0,
                 'upstream':0.0,
                 'downstream':0.0,
                 'upstream;downstream':0.0,
                  }]).T



def foo(s):
    num = 0
    for i in s.index:
        if not 'total' in i:
            num += s[i]
    return num


def main():
    # exonic_variant_file = '1000.Final.snp.JHL_WT_SM.avinput.exonic_variant_function'
    # variant_file = '1000.Final.snp.JHL_WT_SM.avinput.variant_function'

    exonic_variant_file = sys.argv[1] + '.exonic_variant_function'
    variant_file = sys.argv[1] + '.variant_function'

    var_df = pd.concat([annovar_ret(exonic_variant_file), annovar_ret(variant_file)])
    var_df.loc['Total'] = var_df.apply(lambda x: foo(x))
    var_df.loc[:, 1] = var_df.apply(lambda x: round(x / x['Total'] * 100, 2))
    var_df[0] = var_df[0].astype(int)

    var_df.to_csv(sys.argv[2], header=None, sep='\t')


if __name__ == '__main__':
    main()
