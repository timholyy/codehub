import sys
#sys.path.insert(0, "/PERSONALBIO/work/singlecell/s02/.local/lib/python3.9/site-packages/")
#print(sys.path)
import os
os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np
import pandas as pd
import scanpy as sc
import loompy as lp
import glob
import matplotlib.pyplot as plt
import seaborn as sns
import json
import base64
import zlib
import pdb
import argparse
from pyscenic.plotting import plot_binarization
from pyscenic.export import add_scenic_metadata
from pyscenic.cli.utils import load_signatures
import matplotlib as mpl
import matplotlib.pyplot as plt
from scanpy.plotting._tools.scatterplots import plot_scatter
from pyscenic.plotting import plot_rss
from pyscenic.rss import regulon_specificity_scores
from pyscenic.plotting import plot_rss
import matplotlib.pyplot as plt
from adjustText import adjust_text
import seaborn as sns
from pyscenic.binarization import binarize
from pyscenic.rss import regulon_specificity_scores
from pyscenic.utils import load_motifs
import operator as op
print("Finish import package!")

# create basic row and column attributes for the loom file:
def Matrix2Loom(adata, meta, lpath):
    row_attrs = {
        "Gene": np.array(adata.var_names) ,
    }
    col_attrs = {
        "CellID": np.array(adata.obs_names) ,
        "nGene": np.array( np.sum(adata.X.transpose()>0 , axis=0)).flatten() ,
        "nUMI": np.array( np.sum(adata.X.transpose() , axis=0)).flatten() ,
        "ClusterID": np.array(meta['celltype'].values)
    }
    lp.create( lpath, adata.X.transpose(), row_attrs, col_attrs)

#Step1
def Step1Grn(lpath, tfdb, outdir):
    os.system("pyscenic grn {} {} -o {}/adj.csv --num_workers 6".format(lpath,tfdb,outdir))

#Step2-3
def Step2Ctx(fdbjoin, motifdb, lpath, outdir):
    os.system("pyscenic ctx {}/adj.csv \
        {} \
        --annotations_fname {} \
        --expression_mtx_fname {} \
        --output {}/reg.csv \
        --mask_dropouts \
        --num_workers 6".format(outdir,fdbjoin,motifdb,lpath,outdir))

#Step4
def Step4Aucell(adata, lpath, outdir):
    nGenesDetectedPerCellbefore = np.sum(adata.X>0, axis=1)
    nGenesDetectedPerCell = pd.DataFrame(nGenesDetectedPerCellbefore)
    percentiles = nGenesDetectedPerCell.quantile([.01, .05, .10, .50, 1])
    print(percentiles)
    fig, ax = plt.subplots(1, 1, figsize=(8, 5), dpi=150)
    sns.distplot(nGenesDetectedPerCell, norm_hist=False, kde=False, bins='fd')
    for i,x in enumerate(percentiles):
        fig.gca().axvline(x=x, ymin=0,ymax=1, color='red')
        ax.text(x=x, y=ax.get_ylim()[1], s=f'{int(x)} ({percentiles.index.values[i]*100}%)', color='red', rotation=30, size='x-small',rotation_mode='anchor' )
    ax.set_xlabel('# of genes')
    ax.set_ylabel('# of cells')
    fig.tight_layout()
    os.system("pyscenic aucell \
        {} \
        {}/reg.csv \
        --output {}/pyscenic_output.loom \
        --num_workers 6".format(lpath,outdir,outdir))

#downstream analysis
def RssPlot(outdir):
    lf = lp.connect("{}/pyscenic_output.loom".format(outdir), mode='r', validate=False )
    meta = json.loads(zlib.decompress(base64.b64decode( lf.attrs.MetaData )))
    exprMat = pd.DataFrame( lf[:,:], index=lf.ra.Gene, columns=lf.ca.CellID).T
    auc_mtx = pd.DataFrame( lf.ca.RegulonsAUC, index=lf.ca.CellID)
    cellAnnot = pd.concat(
        [
            pd.DataFrame( lf.ca.ClusterID, index=lf.ca.CellID ),
            pd.DataFrame( lf.ca.nGene, index=lf.ca.CellID ),
            pd.DataFrame( lf.ca.nUMI, index=lf.ca.CellID ),
        ],
        axis=1
    )
    cellAnnot.columns = ['ClusterID','nGene','nUMI']
    rss_cellType = regulon_specificity_scores( auc_mtx, cellAnnot['ClusterID'] )
    rss_cellType.T.to_csv("{}/rss.cellType.csv".format(outdir))
    #RSS panel plot
    cats = sorted(list(set(cellAnnot['ClusterID'])))

    fig = plt.figure(figsize=(15, 8))
    for c,num in zip(cats, range(1,len(cats)+1)):
        x=rss_cellType.T[c]
        ax = fig.add_subplot(2,6,num)
        plot_rss(rss_cellType, c, top_n=5, max_n=None, ax=ax)
        ax.set_ylim( x.min()-(x.max()-x.min())*0.05 , x.max()+(x.max()-x.min())*0.05 )
        for t in ax.texts:
            t.set_fontsize(12)
        ax.set_ylabel('')
        ax.set_xlabel('')
        adjust_text(ax.texts, autoalign='xy', ha='right', va='bottom', arrowprops=dict(arrowstyle='-',color='lightgrey'), precision=0.001 )
 
    fig.text(0.5, 0.0, 'Regulon', ha='center', va='center', size='x-large')
    fig.text(0.00, 0.5, 'Regulon specificity score (RSS)', ha='center', va='center', rotation='vertical', size='x-large')
    plt.tight_layout()
    plt.rcParams.update({
        'figure.autolayout': True,
        'figure.titlesize': 'large' ,
        'axes.labelsize': 'medium',
        'axes.titlesize':'large',
        'xtick.labelsize':'medium',
        'ytick.labelsize':'medium'
    })
    plt.savefig("{}/cellType-RSS-top5.pdf".format(outdir), dpi=600, bbox_inches = "tight")
    plt.close(fig)
    return cats,rss_cellType,auc_mtx,cellAnnot

#select top 5 reguon for each celltype
def HeatmapPlot(cats, rss_cellType, auc_mtx, cellAnnot, outdir):
    tmp = []
    for i,c in enumerate(cats):
        tmp.extend(
            list(rss_cellType.T[c].sort_values(ascending=False)[:5].index)
        )
    topreg = []
    for i in tmp:
        if not i in topreg:
            topreg.append(i)

    #topreg = list(set(topreg))
    #Generate a Z-score for each regulon to enable comparison between regulons
    auc_mtx_Z = pd.DataFrame( index=auc_mtx.index )
    for col in list(auc_mtx.columns):
        auc_mtx_Z[ col ] = ( auc_mtx[col] - auc_mtx[col].mean()) / auc_mtx[col].std(ddof=0)
    #Generate a heatmap
    def palplot(pal, names, colors=None, size=1):
        n = len(pal)
        f, ax = plt.subplots(1, 1, figsize=(n * size, size))
        ax.imshow(np.arange(n).reshape(1, n),
              cmap=mpl.colors.ListedColormap(list(pal)),
              interpolation="nearest", aspect="auto")
        ax.set_xticks(np.arange(n) - .5)
        ax.set_yticks([-.5, .5])
        ax.set_xticklabels([])
        ax.set_yticklabels([])
        colors = n * ['k'] if colors is None else colors
        for idx, (name, color) in enumerate(zip(names, colors)):
            ax.text(0.0+idx, 0.0, name, color=color, horizontalalignment='center', verticalalignment='center')
        return f
    colors = sns.color_palette('bright',n_colors=len(cats) )
    colorsd = dict( zip( cats, colors ))
    colormap = [ colorsd[x] for x in cellAnnot['ClusterID'] ]
    sns.set()
    sns.set(font_scale=0.8)
    fig = palplot( colors, cats, size=1.0)
    plt.savefig("{}/cellType-heatmap-legend-top5.pdf".format(outdir), dpi=600, bbox_inches = "tight")
    plt.close(fig)
    sns.set(font_scale=1.2)
    g = sns.clustermap(auc_mtx_Z[topreg], annot=False,  square=False,  linecolor='gray',
        yticklabels=False, xticklabels=True, vmin=-2, vmax=6, row_colors=colormap,
        cmap="YlGnBu", figsize=(21,16) )
    g.cax.set_visible(True)
    g.ax_heatmap.set_ylabel('')
    g.ax_heatmap.set_xlabel('')
#SBATCH   --dependency=afterok:660205:+5
    plt.savefig("{}/cellType-heatmap-top5.pdf".format(outdir), dpi=600, bbox_inches = "tight")
    plt.close(fig)

    ###top5 average heatmap
    rss_cellType_top_average = rss_cellType.loc[cats, topreg]
    rss_cellType_top_average.to_csv(os.path.join(outdir,'average.cellType-heatmap-top5.csv'), index=True,header=True)
    sns.set(font_scale=1,context="paper")
    g =sns.clustermap(data=rss_cellType_top_average.T,row_cluster=False,col_cluster=False)
    g.cax.set_visible(True)
    g.ax_heatmap.set_ylabel('')
    plt.savefig("{}/average.cellType-heatmap-top5.pdf".format(outdir), dpi=600, bbox_inches = "tight")
    ####top5 average heatmap scale
    sns.set(font_scale=1,context="paper")
    g =sns.clustermap(data=rss_cellType_top_average.T,row_cluster=False,col_cluster=False,center=0,z_score=0)
    g.cax.set_visible(True)
    g.ax_heatmap.set_ylabel('')
    plt.savefig("{}/average.scale.cellType-heatmap-top5.pdf".format(outdir), dpi=600, bbox_inches = "tight")
    

    #Generate a binary regulon activity matrix
    binary_mtx, auc_thresholds = binarize( auc_mtx, num_workers=6 )
    binary_mtx.head()
    # select regulons:
    r = topreg

    fig, axs = plt.subplots(1, 5, figsize=(12, 4), dpi=150, sharey=False)
    for i,ax in enumerate(axs):
        sns.distplot(auc_mtx[ r[i] ], ax=ax, norm_hist=True, bins=100)
        ax.plot( [ auc_thresholds[ r[i] ] ]*2, ax.get_ylim(), 'r:')
        ax.title.set_text( r[i] )
        ax.set_xlabel('')
    
    fig.text(-0.01, 0.5, 'Frequency', ha='center', va='center', rotation='vertical', size='large')
    fig.text(0.5, -0.01, 'AUC', ha='center', va='center', rotation='horizontal', size='large')

    fig.tight_layout()
    fig.savefig('{}/cellType-binaryPlot2.pdf'.format(outdir), dpi=600, bbox_inches='tight')
    plt.close(fig)

 #view motif
def ViewMotif(f_motif, outdir):
    df_motifs = load_motifs('{}/reg.csv'.format(outdir))
    base_url = "http://motifcollections.aertslab.org/v9/logos/"
    f=open(os.path.join(outdir,f_motif),"w")
    f.write("TF,motifID\n")

    def create_url(motif_id):
        return '{}{}.png'.format("", motif_id)

    df_motifs_re = df_motifs.sort_values([('Enrichment','NES')], ascending=False).reset_index()
    for index,row in df_motifs_re.iterrows():
        tf=row[0]
        tfid=row[1]
        url = create_url(tfid)
        f.write("%s,%s\n" %(tf,url))
    f.close()

def main():
    #csv = "/PERSONALBIO/work/singlecell/s02/software/script/pyScenic/matrix.csv"
    #meta = "/PERSONALBIO/work/singlecell/s02/software/script/pyScenic/metadata.txt"
    #lpath="/PERSONALBIO/work/singlecell/s02/software/script/pyScenic/matrix.loom"
    #tfdb="/PERSONALBIO/work/singlecell/s02/software/script/pyScenic/database/resources.aertslab.org/cistarget/tf_lists/allTFs_mm.txt"
    #featuredb = "/PERSONALBIO/work/singlecell/s02/software/script/pyScenic/database/mus_musculus/mm10/refseq_r80/mc_v10_clust/gene_based/*feather"
    #fdbjoin = ' '.join( glob.glob(featuredb) )
    #motifdb = "/PERSONALBIO/work/singlecell/s02/software/script/pyScenic/database/resources.aertslab.org/cistarget/motif2tf/motifs-v9-nr.mgi-m0.001-o0.0.tbl"
    f_motif="tf.motif.figure.csv"
    
    #f_pyscenic_output = "pyscenic_output.loom"
    #outdir = "./result"

    parser = argparse.ArgumentParser(description='pyscenic')
    parser.add_argument("--matrix","-m",required=True, dest='matrix',help='expression matrix,split by ,',type=str)
    parser.add_argument("--meta","-e",required=True, dest='meta',help='meta info,split by table',type=str)
    parser.add_argument("--species","-s",required=True, dest='species',help='species,hsa or mmu',type=str)
    parser.add_argument("--outdir","-o",required=True, dest='outdir',help='result directory',type=str)
    args = parser.parse_args()
    
    genome_config="/PERSONALBIO/work/singlecell/s02/software/script/pyScenic/ref.json"
    genome_dic=json.load(open(genome_config))
    species = args.species
    print(species)
    print(args.outdir)
    tfdb=genome_dic[species]['tf']
    featuredb=genome_dic[species]['feature']
    motifdb=genome_dic[species]['motif']
    fdbjoin = ' '.join( glob.glob(featuredb) )

    outdir = args.outdir
    lpath = os.path.join(outdir,"matrix.loom")
    adata = sc.read_csv(args.matrix)
    meta = pd.read_csv(args.meta,delimiter='\t', index_col=0)
    
    Matrix2Loom(adata, meta, lpath)
    Step1Grn(lpath, tfdb, outdir)
    Step2Ctx(fdbjoin, motifdb, lpath, outdir)
    Step4Aucell(adata, lpath, outdir)
    cats, rss_cellType, auc_mtx, cellAnnot = RssPlot(outdir)
    HeatmapPlot(cats, rss_cellType, auc_mtx, cellAnnot, outdir)
    ViewMotif(f_motif, outdir)

if __name__ == '__main__':
    main()
