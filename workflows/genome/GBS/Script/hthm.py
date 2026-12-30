import sys
from collections import defaultdict
from cyvcf2 import VCF


def cuiStat(vcf, out):
    d = defaultdict(lambda: defaultdict(int))
    with open(out, 'w') as fo:
        v = VCF(vcf)
        samples = v.samples
        flag = 0
        for variant in v:
            # gt_types is array of 0,1,2,3==HOM_REF, HET, UNKNOWN, HOM_ALT
            GTs = variant.gt_types

            for sample, GT in zip(samples, GTs):
                d[sample][GT] += 1 

                if variant.is_snp:
                    flag = 1
                    if variant.is_transition and GT in {1, 3}:
                        d[sample]['ts'] += 1
                    elif not variant.is_transition and GT in {1, 3}:
                        d[sample]['tv'] += 1

                elif variant.is_indel:
                    flag = 2
                    if variant.is_deletion and GT in {1, 3}:
                        d[sample]['del'] += 1
                    elif not variant.is_deletion and GT in {1, 3}:
                        d[sample]['ins'] += 1

        if flag == 0:       
            fo.write('\t'.join(['Sample', 'HOM_REF', 'HET', 'UNKNOWN', 'HOM_ALT']) + '\n')
            for sample in samples:
                fo.write('{}\t{}\t{}\t{}\t{}\n'.format(sample, d[sample][0], d[sample][1], d[sample][2], d[sample][3]))

        elif flag == 1:       
            fo.write('\t'.join(['Sample', 'HOM_REF', 'HET', 'UNKNOWN', 'HOM_ALT', 'Ts', 'Tv', 'Ts/Tv']) + '\n')
            for sample in samples:
                fo.write('{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4f}\n'.format(sample, d[sample][0], d[sample][1], d[sample][2], d[sample][3], d[sample]['ts'], d[sample]['tv'], d[sample]['ts']/d[sample]['tv']))

        elif flag == 2:       
            fo.write('\t'.join(['Sample', 'HOM_REF', 'HET', 'UNKNOWN', 'HOM_ALT', 'Insertion', 'Deletion']) + '\n')
            for sample in samples:
                fo.write('{}\t{}\t{}\t{}\t{}\t{}\t{}\n'.format(sample, d[sample][0], d[sample][1], d[sample][2], d[sample][3], d[sample]['ins'], d[sample]['del']))


def stat(vcf, out):
    d = defaultdict(lambda: defaultdict(int))
    with open(out, 'w') as fo:
        fo.write('\t'.join(['Sample', 'HOM_REF', 'HET', 'UNKNOWN', 'HOM_ALT']) + '\n')
        vcf = VCF(vcf)
        samples = vcf.samples
        for variant in vcf:
            # gt_types is array of 0,1,2,3==HOM_REF, HET, UNKNOWN, HOM_ALT
            GTs = variant.gt_types
            for sample, GT in zip(samples, GTs):
                d[sample][GT] += 1
        for sample in samples:
            fo.write('{}\t{}\t{}\t{}\t{}\n'.format(sample, d[sample][0], d[sample][1], d[sample][2], d[sample][3]))


def stat_bsa(vcf, out):
    d = defaultdict(lambda: defaultdict(int))
    with open(out, 'w') as fo:
        fo.write('\t'.join(['Sample', 'HOM_REF', 'HET', 'HOM_ALT']) + '\n')
        vcf = VCF(vcf)
        samples = vcf.samples
        for variant in vcf:
            # gt_types is array of 0,1,2,3==HOM_REF, HET, UNKNOWN, HOM_ALT
            GTs = variant.gt_types
            for sample, GT in zip(samples, GTs):
                d[sample][GT] += 1
        for sample in samples:
            fo.write('{}\t{}\t{}\t{}\n'.format(sample, d[sample][0], d[sample][1], d[sample][3]))


if __name__ == '__main__':
    vcf = sys.argv[1]  # 'Total.final_snps.vcf'
    out = sys.argv[2]  # 'Total.snp.stat.xls'
    cuiStat(vcf, out)
