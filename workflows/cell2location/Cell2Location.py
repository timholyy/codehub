import argparse

parse = argparse.ArgumentParser(description="cell2location")
parse.add_argument("--sc_input", help="scRNA-seq data", type=str, required=True)
parse.add_argument(
    "--sc_format",
    help="the format of sc_input file",
    choices=["h5ad", "tsv", "arrow"],
    required=True,
)
parse.add_argument("--outdir", help="the output dir", type=str)
parse.add_argument("--celllabels", help="the file of celltype", type=str, required=True)
parse.add_argument(
    "--sp_input", help="ST data", type=str, required=True
)
parse.add_argument("--sp_name", help="the name of ST data", type=str, required=True)
parse.add_argument(
    "--batch", help="the batch information in sc_adata.obs", type=str, default="Sample"
)

args = parse.parse_args()
sc_input = args.sc_input
sc_format = args.sc_format
outdir = args.outdir
celllabels = args.celllabels
sp_input = args.sp_input
sp_name = args.sp_name
batch = args.batch

for test using only
sc_input = "matrix.tsv.gz"
sc_format = "tsv"
outdir = "Ctrl_C2L"
celllabels = (
    "metadata.tsv"
)
sp_input = "Ctrl"
sp_name = "Ctrl"
batch = "sample"
import os
from pathlib import Path
import math
import pandas as pd
import numpy as np
from scipy.sparse import csr_matrix
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib import rcParams
import seaborn as sns

import scanpy as sc
import scvi
import cell2location
import stlearn as st


if os.path.exists(outdir) is not True:
    os.mkdir(outdir)

os.system("cd %s" % (outdir))
sc.settings.verbosity = 3
sc.settings.set_figure_params(dpi=300, facecolor="white")

if sc_format == "tsv":
    sc_adata = sc.read_csv(sc_input,delimiter='\t',dtype='int32')
    sc_adata.X = csr_matrix(sc_adata.X, dtype=np.int32)
elif sc_format == "arrow":
    raw_count = pd.read_feather(sc_input).set_index(keys="Index",drop=True)
    sc_adata = sc.AnnData(X=csr_matrix(raw_count, dtype=np.int32),dtype='int32', obs=raw_count, var=None)
elif sc_format == "h5ad":
    sc_adata = sc.read(sc_input)
else:
    raise Exception("输入数据格式应该为tsv、h5ad、arrow")

sc_adata.var_names_make_unique()

# ==========================================
# cell filter
# ==========================================
celllabels = pd.read_csv(celllabels, index_col=0,sep='\t')
sc_adata = sc_adata[celllabels.index, :]
sc_adata.obs.loc[:,"CellType"] = celllabels.CellType.astype("category")
sc_adata.obs.loc[:,"Sample"] = celllabels["Sample"]
sc_adata = sc_adata[~sc_adata.obs["CellType"].isna(), :]
try:
    sc_adata.obs[batch]
except KeyError:
    print("KeyError:'Sample' is not exist in sc_adata.obs,plesae set this information")
    exit(0)

# ==========================================
# gene filter
# ==========================================
sc_adata.var.loc[:,"MT_gene"] = sc_adata.var_names.str.startswith("MT-")
sc_adata.obsm["MT"] = sc_adata[:, sc_adata.var["MT_gene"].values].X.toarray()
sc_adata = sc_adata[:, ~sc_adata.var["MT_gene"].values]

keep = cell2location.utils.filtering.filter_genes(
    sc_adata, 
    cell_count_cutoff=5, 
    cell_percentage_cutoff2=0.03, 
    nonz_mean_cutoff=1.12
    )
sc_adata = sc_adata[:, keep].copy()

# ==========================================
# Spatial data
# ==========================================
adata_vis = sc.read_visium(path=sp_input, library_id=sp_name)
adata_vis.var_names_make_unique()
adata_vis.obs["Sample"] = sp_name
adata_vis.var.loc[:,"MT_gene"] = adata_vis.var_names.str.startswith("MT-")
adata_vis.obsm["MT"] = adata_vis[:, adata_vis.var["MT_gene"].values].X.toarray()
adata_vis = adata_vis[:, ~adata_vis.var.MT_gene]

# ==========================================
# Train model
# ==========================================
TF_CPP_MIN_LOG_LEVEL = 0
batch_key = batch if len(set(sc_adata.obs[batch])) > 1 else None
cell2location.models.RegressionModel.setup_anndata(
    adata=sc_adata,
    labels_key="CellType", # cell type, covariate used for constructing signatures
    batch_key=batch_key,
)
# Use all data for training (validation not implemented yet, train_size=1)
mod = cell2location.models.RegressionModel(sc_adata)
mod.view_anndata_setup()
mod.train(max_epochs=500, train_size=1, lr=0.002)
mod.save(f"{outdir}/sc_model", overwrite=True)
# mod = cell2location.models.RegressionModel.load(f"{outdir}/sc_model", sc_adata)

# In this section, we export the estimated cell abundance (summary of the posterior distribution).
sc_adata = mod.export_posterior(sc_adata, sample_kwargs={"num_samples": 1000})

# ==========================================
# 每个基因在每类细胞中的表达（signature）
# ==========================================
keys = [f"means_per_cluster_mu_fg_{i}" for i in sc_adata.uns["mod"]["factor_names"]]
if "means_per_cluster_mu_fg" in sc_adata.varm.keys():
    inf_aver = sc_adata.varm["means_per_cluster_mu_fg"][keys].copy()
else:
    inf_aver = sc_adata.var[keys].copy()

inf_aver.columns = sc_adata.uns["mod"]["factor_names"]
intersect = np.intersect1d(adata_vis.var_names, inf_aver.index)
adata_vis = adata_vis[:, intersect].copy()
inf_aver = inf_aver.loc[intersect, :].copy()

# ==========================================
# Spatial mapping
# ==========================================
cell2location.models.Cell2location.setup_anndata(adata=adata_vis)
mod = cell2location.models.Cell2location(
    adata_vis,
    cell_state_df=inf_aver,
    N_cells_per_location=30,
    detection_alpha=200,
)

mod.train(
    max_epochs=3000,
    batch_size=None, # train using full data (batch_size=None)
    # use all data points in training because
    # we need to estimate cell abundance at all locations
    train_size=1,
)
mod.save(Path(outdir).joinpath("st_model"), overwrite=True)

adata_vis = mod.export_posterior(
    adata_vis, sample_kwargs={"num_samples": 1000, "batch_size": mod.adata.n_obs}
)

# ==========================================
# Visualising cell abundance in spatial coordinates
# ==========================================
adata_vis.obs[adata_vis.uns["mod"]["factor_names"]] = adata_vis.obsm[
    "q05_cell_abundance_w_sf"
]
adata_vis.obs[adata_vis.uns["mod"]["factor_names"]].to_csv(Path(outdir).joinpath(f"{sp_name}_spatial_deconvolution.tsv"),sep='\t')
adata_vis.obsm["spatial"] = adata_vis.obsm["spatial"].astype(int)

# plot in spatial coordinates
with mpl.rc_context({"axes.facecolor": "black", "figure.figsize": [9, 5]}):
    for i in list(set(sc_adata.obs["CellType"])):
        sc.pl.spatial(
            adata_vis,
            cmap="PuRd",
            color=i,
            # size=1.3,
            img_key="hires",
            vmin=0.05,
            vmax="p99.2",# limit color scale at 99.2% quantile of cell abundance
        )
        plt.savefig(
            Path(outdir).joinpath(f"{sp_name}_{i}_spatial.pdf"),
            bbox_inches="tight",
        )

for num in range(math.ceil(len(set(sc_adata.obs["CellType"])) / 7)):
    clust_labels = list(set(sc_adata.obs["cluster"]))[num * 7 : (num + 1) * 7]
    clust_col = ["" + str(i) for i in clust_labels]
    with mpl.rc_context({"figure.figsize": (20, 15)}):
        fig = cell2location.plt.plot_spatial(
            adata=adata_vis,
            # labels to show on a plot
            color=clust_col,
            labels=clust_labels,
            show_img=True,
            style="fast", # 'fast' (white background) or 'dark_background'
            max_color_quantile=0.992,
            circle_diameter=6, # size of locations (adjust depending on figure size)
            colorbar_position="right",
        )
        plt.savefig(
            Path(outdir).joinpath(f"{sp_name}_{'_'.join(clust_col)}_spatial.pdf"),
            bbox_inches="tight",
        )

# ==========================================
# Downstream analysis NMF
# ==========================================
# compute KNN using the cell2location output stored in adata.obsm
sc.pp.neighbors(adata_vis, use_rep="q05_cell_abundance_w_sf", n_neighbors=15)
sc.tl.leiden(adata_vis, resolution=0.5, key_added="Spatial_Cluster")
sc.tl.umap(adata_vis, min_dist=0.3, spread=1)

# plot in spatial coordinates
with mpl.rc_context({"axes.facecolor": "black", "figure.figsize": [9, 6]}):
    sc.pl.spatial(
        adata_vis, color=["Spatial_Cluster"], size=1.3, img_key="hires", alpha=0.8
    )
    plt.savefig(outdir + "/" + sp_name + ".cluster.spatial.pdf", bbox_inches="tight")

####Identifying cellular compartments / tissue zones using NMF
res_dict, adata_vis = cell2location.run_colocation(
    adata_vis,
    model_name="CoLocatedGroupsSklearnNMF",
    train_args={
        "n_fact": np.arange(11, 13),  # IMPORTANT: use a wider range of the number of factors (5-30)
        "sample_name_col": "sample",  # columns in adata_vis.obs that identifies sample
        "n_restarts": 3,  # number of training restarts
    },
    export_args={"path": f"{outdir}/NMF/"},
)

# Here we plot the NMF weights (Same as saved to `CellType_fractions_heatmap`)
res_dict["n_fact12"]["mod"].plot_CellType_loadings()
plt.savefig(outdir + "/" + sp_name + ".NMF.celltype.pdf", bbox_inches="tight")

# select top percent cell as spot celltype
spot_mixtures = adata_vis.obs[adata_vis.uns["mod"]["factor_names"]]
labels = spot_mixtures.idxmax(axis=1)  # 选择分数最高的细胞类型
spot_mixtures.columns = [
    col.replace("q05cell_abundance_w_sf_", "") for col in spot_mixtures
]
adata_vis.obs["CellType"] = labels
adata_vis.obs["CellType"] = adata_vis.obs["CellType"].astype("category")
spot_mixtures = spot_mixtures.loc[adata_vis.obs["CellType"].index,]
adata_vis.uns["CellType"] = spot_mixtures
st.pl.cluster_plot(adata_vis, use_label="CellType")
plt.savefig(outdir + "/" + "celltype.pdf")
plt.close()

clust_labels = list(set(sc_adata.obs["cluster"]))[0:6]
clust_col = ["" + str(i) for i in clust_labels][0:6]

slide = cell2location.utils.select_slide(adata_vis, sp_name)

with mpl.rc_context({"figure.figsize": (20, 15)}):
    fig = cell2location.plt.plot_spatial(
        adata=slide,
        # labels to show on a plot
        color=clust_col,
        labels=clust_labels,
        show_img=True,
        reorder_cmap=range(0, 6),
        # 'fast' (white background) or 'dark_background'
        style="fast",
        # limit color scale at 99.2% quantile of cell abundance
        max_color_quantile=0.992,
        # size of locations (adjust depending on figure size)
        circle_diameter=6,
        colorbar_position="right",
    )
    plt.savefig(
    outdir + "/" + sp_name + "." + "allcelltype.spatial.pdf", bbox_inches="tight"
    )

adata_vis.write_h5ad(Path(outdir).joinpath("adata_st.h5ad"),compression="lzf")
sc_adata.write_h5ad(Path(outdir).joinpath("adata_sc.h5ad"),compression="lzf")
import joblib
joblib.dump(res_dict, f"{outdir}/res_dict.joblib.gz",compress=3)
# pre_res = joblib.load(f"{WORK_DIR}/GSEA/C2_GSEA.joblib.gz")