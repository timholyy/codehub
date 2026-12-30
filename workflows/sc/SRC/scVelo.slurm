velocyto run  -b    . /A1/outs/filtered_feature_bc_matrix/barcodes.tsv.gz  \
                             possorted_genome_bam.bam  \
                            /PERSONALBIO/work/singlecell/s00/software/script/SingleCell_Reference/refdata-gex-GRCh38-2020-A/genes/genes.gtf
source /PERSONALBIO/work/singlecell/s04/personal/zhaoyunfei/conda/bin/activate /PERSONALBIO/work/singlecell/s04/personal/zhaoyunfei/conda/envs/scRNA
python    /PERSONALBIO/work/singlecell/s04/personal/zhaoyunfei/scVelo/scvelo_20210811.py  \
             --loomlist     *list    \
             --outdir      结果输出路径   \
             --sample    样本名称   \
              --cluster    样本细胞类型注释信息   \
             --xy   UMAP坐标
