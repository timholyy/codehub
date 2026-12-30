import os
import re
import pdb
import argparse
import shutil
import anndata as ad
import pandas as pd
import ktplotspy as kpy
import matplotlib.pyplot as plt
from plotnine import ggsave
from cellphonedb.src.core.methods import cpdb_statistical_analysis_method
import numpy as np
np.seterr(divide='ignore',invalid='ignore')

outdir = "./"

#https://ktplotspy.readthedocs.io/en/latest/notebooks/tutorial.html#Saving-the-plots
def CpdbStatistical(cpdb_file_path,meta_file_path,counts_file_path,\
                    counts_data,output_path,output_suffix):
    deconvoluted, means, pvalues, significant_means = \
             cpdb_statistical_analysis_method.call(
    cpdb_file_path = "/PERSONALBIO/work/singlecell/s02/software/script/cellphoneDB/cellphonedb-data-4.1.0/cellphonedb.zip",
    meta_file_path = meta_file_path,
    counts_file_path = counts_file_path,
    counts_data = 'hgnc_symbol',
    output_path = output_path,
    output_suffix=output_suffix,separator="|")

def ReadInfo(outdir,prefix):
    means = pd.read_csv(os.path.join(outdir,"statistical_analysis_means_"+prefix+".txt"), sep="\t")
    pvals = pd.read_csv(os.path.join(outdir,"statistical_analysis_pvalues_"+prefix+".txt"), sep="\t")
    decon = pd.read_csv(os.path.join(outdir,"statistical_analysis_deconvoluted_"+prefix+".txt"), sep="\t")
    adata = ad.read_h5ad(os.path.join(outdir,"cellphonedb.h5ad"))
    return means,pvals,decon,adata

def GetGenes(means,pvals,decon,adata):
    splitby_key, return_table = None, True
    celltype_key = "celltype"
    lr_interactions = kpy.plot_cpdb(
        adata=adata,
        means=means,
        pvals=pvals,
        celltype_key=celltype_key,
        return_table=return_table,
        splitby_key=splitby_key,
        cell_type1=".",
        cell_type2=".",
    )
    interactions = means[["interacting_pair", "gene_a", "gene_b", "partner_a", "partner_b", "receptor_a", "receptor_b"]].copy()
    interactions["converted"] = [re.sub("-", " ", x) for x in interactions.interacting_pair]
    interactions["converted"] = [re.sub("_", "-", x) for x in interactions.interacting_pair]
    interactions_subset = interactions[interactions["converted"].isin(list(lr_interactions.interaction_group))].copy()
    # handle complexes gently
    tm0 = {kx: rx.split("_") for kx, rx in interactions_subset.interacting_pair.items()}
    if any([len(x) > 2 for x in tm0.values()]):
        complex_id, simple_id = [], []
        for i, j in tm0.items():
            if len(j) > 2:
                complex_id.append(i)
            elif len(j) == 2:
                simple_id.append(i)
        _interactions_subset = interactions_subset.loc[complex_id].copy()
        _interactions_subset_simp = interactions_subset.loc[simple_id].copy()
        complex_idx1 = [i for i, j in _interactions_subset.partner_b.items() if re.search("complex:", j)]
        complex_idx2 = [i for i, j in _interactions_subset.partner_a.items() if re.search("complex:", j)]
        # complex_idx
        simple_1 = list(_interactions_subset.loc[complex_idx1, "interacting_pair"])
        simple_2 = list(_interactions_subset.loc[complex_idx2, "interacting_pair"])
        partner_1 = [re.sub("complex:", "", b) for b in _interactions_subset.loc[complex_idx1, "partner_b"]]
        partner_2 = [re.sub("complex:", "", a) for a in _interactions_subset.loc[complex_idx2, "partner_a"]]
        for i, _ in enumerate(simple_1):
            simple_1[i] = re.sub(partner_1[i] + "_|_" + partner_1[i], "", simple_1[i])
        for i, _ in enumerate(simple_2):
            simple_2[i] = re.sub(partner_2[i] + "_|_" + partner_2[i], "", simple_2[i])
        tmpdf = pd.concat([pd.DataFrame(zip(simple_1, partner_1)), pd.DataFrame(zip(partner_2, simple_2))])
        #tmpdf.index = complex_id
        tmpdf.columns = ["id_a", "id_b"]
    else:
        tm0 = pd.DataFrame(tm0).T
        tm0.columns = ["id_a", "id_b"]
        tmpdf = tm0
        interactions_subset = pd.concat([interactions_subset, tm0], axis=1)
    return tmpdf 

def PlotAll(means,pvals,decon,adata,outdir):
    #plot number of signifcant interactions
    if os.path.exists("{}/{}".format(outdir,"InteractionsNum")):
        print("GeneSet path exist!!!")
    else:
        os.makedirs("{}/{}".format(outdir,"InteractionsNum"))
    fig = plt.figure()
    kpy.plot_cpdb_heatmap(adata=adata,pvals=pvals,celltype_key="celltype",
                          figsize=(5, 5),
                          title="Sum of significant interactions",
                          symmetrical=False,
                          )
    plt.savefig("{}/{}/num.significant.L-R.interactions.pdf".format(outdir,"InteractionsNum"), dpi=600, bbox_inches = "tight")
    plt.close(fig)
    fig = plt.figure()
    # save tablee
    heatmapdf = kpy.plot_cpdb_heatmap(adata=adata,pvals=pvals,celltype_key="celltype",
                          title="Sum of significant interactions",
                          symmetrical=False,return_tables = True,
                          )
    heatmapdf['interaction_edges'].to_csv("{}/{}/num.significant.L-R.interactions.csv".format(outdir,"InteractionsNum"))

    kpy.plot_cpdb_heatmap(adata=adata,pvals=pvals,celltype_key="celltype",
                          figsize=(5, 5),
                          title="Sum of significant interactions",
                          symmetrical=True,
                          )
    plt.savefig("{}/{}/num.significant.interactions.pdf".format(outdir,"InteractionsNum"), dpi=600, bbox_inches = "tight")
    plt.close(fig)
    heatmapdf = kpy.plot_cpdb_heatmap(adata=adata,pvals=pvals,celltype_key="celltype",
                          title="Sum of significant interactions",
                          symmetrical=True,return_tables = True,
                )
    heatmapdf['interaction_edges'].to_csv("{}/{}/num.significant.interactions.csv".format(outdir,"InteractionsNum"))
   #gene_family parameters can set display gene set
    #eg:chemokines, th1, th2, th17, treg, costimulatory, coinhibitory
    #custom_gene_family=dict(familyA=gene_list)

    if os.path.exists("{}/{}".format(outdir,"Interactions")):
        print("Interactions path exist!!!")
    else:
        os.makedirs("{}/{}".format(outdir,"Interactions"))
    p = kpy.plot_cpdb(adata=adata,cell_type1=".",cell_type2=".",  # this means all cell-types
                  means=means,pvals=pvals,celltype_key="celltype",
                  figsize=(35, 55),
                  title="interacting interactions!",
                 )
    ggsave(p,"{}/Interactions/all.interacting.interactions.png".format(outdir),limitsize=False)
    ggsave(p,"{}/Interactions/all.interacting.interactions.pdf".format(outdir),limitsize=False)
    df = kpy.plot_cpdb(adata=adata,cell_type1=".",cell_type2=".",  # this means all cell-types
                  means=means,pvals=pvals,celltype_key="celltype",return_table = True
         )
    df.to_csv("{}/Interactions/all.interacting.interactions.csv".format(outdir))
    #display each celltype
    for ctype in adata.obs["celltype"].unique():
        p = kpy.plot_cpdb(adata=adata,cell_type1=ctype,cell_type2=".",
            means=means,pvals=pvals,celltype_key="celltype",
            figsize=(20, 25),
            title="interacting interactions!",
            )
        ggsave(p,"{}/Interactions/{}.interacting.interactions.png".format(outdir,ctype))
        ggsave(p,"{}/Interactions/{}.interacting.interactions.pdf".format(outdir,ctype))

    #chose gene set display
    if os.path.exists("{}/{}".format(outdir,"GeneSet")):
        print("GeneSet path exist!!!")
    else:
        os.makedirs("{}/{}".format(outdir,"GeneSet"))
    genesets = ["chemokines","th1","th2","th17","treg","costimulatory","coinhibitory"]
    for g in genesets: 
        p = kpy.plot_cpdb(adata=adata,cell_type1=".",cell_type2=".",
                  means=means,pvals=pvals,celltype_key="celltype",
                  gene_family=g,
                  figsize=(25, 4),
                 )
        ggsave(p,"{}/GeneSet/{}.interactions.png".format(outdir,g))
        ggsave(p,"{}/GeneSet/{}.interactions.pdf".format(outdir,g))
        df = kpy.plot_cpdb(adata=adata,cell_type1=".",cell_type2=".",
                  means=means,pvals=pvals,celltype_key="celltype",return_table = True)
        df.to_csv("{}/GeneSet/{}.interactions.csv".format(outdir,g))

    #plot chord for each celltype and each gene
    if os.path.exists("{}/{}".format(outdir,"InteractionsIntensity")):
        print("PairIntensity path exist!!!")
    else:
        os.makedirs("{}/{}".format(outdir,"InteractionsIntensity"))
    intersect = GetGenes(means,pvals,decon,adata)
    #for ctype in adata.obs["celltype"].unique():
    for gene in list(set(list(intersect.id_a) + list(intersect.id_b))):
    #for gene in decon["gene_name"].unique():
    #for gene in list(set(pvals["gene_a"]))+list(set(pvals["gene_b"])):
        print(gene)
        fig = plt.figure()
        kpy.plot_cpdb_chord(adata=adata,cell_type1=".",cell_type2=".",
                        means=means,pvals=pvals,deconvoluted=decon,
                        celltype_key="celltype",
                        genes=[gene],
                        figsize=(6, 6),
                        remove_self=False,
        )
        plt.savefig("{}/InteractionsIntensity/{}.chord.interactions.pdf".format(outdir,gene), dpi=600, bbox_inches = "tight")
        plt.close(fig) 


def ParserInput():
    parser = argparse.ArgumentParser(description='cellphonedb')
    parser.add_argument("--rds","-r",required=True, dest='rds',help='rds path',type=str)
    parser.add_argument("--outdir","-o",required=True, dest='outdir',help='result directory',type=str)
    parser.add_argument("--species","-s",required=True, dest='species',help='species,hsa or mmu',type=str)
    parser.add_argument("--idents","-i",required=True, dest='idents',help='seurat or colnums of meta.data',type=str)
    parser.add_argument("--prefix","-p",required=True, dest='prefix',help='result file prefix',type=str)
    parser.add_argument("--step","-t",required=False, dest='step',help='run step',type=str,default="1,2,3")
    parser.add_argument("--cluster","-c",required=False, dest='cluster',help='cluster select',type=str,default="all")
    parser.add_argument("--sample","-a",required=False, dest='sample',help='sample select',type=str,default="all")
    args = parser.parse_args()
    return args

def PrepareResult(outdir,prefix):
    if os.path.exists("{}/{}".format(outdir,"cellphonedb")):
        print("cellphonedb path exist!!!")
    else:
        os.makedirs("{}/{}".format(outdir,"cellphonedb"))
    shutil.copytree("{}/{}".format(outdir,"InteractionsIntensity"),"{}/{}/InteractionsIntensity".format(outdir,"cellphonedb"))
    shutil.copytree("{}/{}".format(outdir,"Interactions"),"{}/{}/Interactions".format(outdir,"cellphonedb"))
    shutil.copytree("{}/{}".format(outdir,"GeneSet"),"{}/{}/GeneSet".format(outdir,"cellphonedb"))
    shutil.copytree("{}/{}".format(outdir,"InteractionsNum"),"{}/{}/InteractionsNum".format(outdir,"cellphonedb"))
    shutil.copy("{}/statistical_analysis_means_{}.txt".format(outdir,prefix),"{}/{}".format(outdir,"cellphonedb"))
    shutil.copy("{}/statistical_analysis_pvalues_{}.txt".format(outdir,prefix),"{}/{}".format(outdir,"cellphonedb"))
    shutil.copy("{}/statistical_analysis_deconvoluted_{}.txt".format(outdir,prefix),"{}/{}".format(outdir,"cellphonedb"))
    shutil.copy("{}/statistical_analysis_significant_means_{}.txt".format(outdir,prefix),"{}/{}".format(outdir,"cellphonedb"))
    shutil.copy("/PERSONALBIO/work/singlecell/s02/software/script/cellphoneDB/CellphoneDB.README.pdf","{}/{}".format(outdir,"cellphonedb"))
  
def main():
    args = ParserInput()
    cpdb_file_path = "/PERSONALBIO/work/singlecell/s02/software/script/cellphoneDB/cellphonedb-data-4.1.0/cellphonedb.zip"
    counts_data = "hgnc_symbol"
    meta_file_path = os.path.join(args.outdir,"cellphonedb_meta.txt")
    counts_file_path = os.path.join(args.outdir,"cellphonedb_count.txt")
    print(counts_file_path)
    idents = args.idents
    species = args.species
    output_path = args.outdir
    output_suffix = args.prefix
    #step 1:prepare input file
    if '1' in args.step :
        cmdrun = "Rscript /PERSONALBIO/work/singlecell/s02/software/script/cellphoneDB/seuart2h5ad.R --rds {} --idents {} --species {} --outdir {} --cluster {} --sample {}".format(args.rds,idents,species,output_path,args.cluster,args.sample)
        os.system(cmdrun)
    if '2' in args.step:
        CpdbStatistical(cpdb_file_path=cpdb_file_path,meta_file_path=meta_file_path,\
                   counts_file_path=counts_file_path,counts_data=counts_data,\
                   output_path=output_path,output_suffix=output_suffix)
    
    means,pvals,decon,adata = ReadInfo(output_path,output_suffix)
    meta = pd.read_csv(meta_file_path, sep="\t")
    adata.obs["celltype"] =meta["cell_type"].values
    PlotAll(means,pvals,decon,adata,output_path)
    PrepareResult(output_path,output_suffix)
    
if __name__ == '__main__':
    main()
