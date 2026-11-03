"""
Correr scMalignantFinder sobre las celulas tumorales exportadas en el paso 01.

SETUP (una sola vez), en el mismo servidor:

    conda create -n scmalignant python=3.10.10
    conda activate scmalignant
    pip install scMalignantFinder scanpy anndata

Descarga (una sola vez) el modelo preentrenado desde Zenodo y colocalo en
./pretrained_model/ :

    https://zenodo.org/records/17888140/files/model.joblib
    https://zenodo.org/records/17888140/files/ordered_feature.tsv

    mkdir -p pretrained_model
    cd pretrained_model
    wget https://zenodo.org/records/17888140/files/model.joblib
    wget https://zenodo.org/records/17888140/files/ordered_feature.tsv
    cd ..

Luego, con el entorno conda activado y parado en el mismo directorio donde
corriste el script 01 (que crea ./scMalignantFinder_input/):

    python 02_run_scMalignantFinder.py
"""

import pandas as pd
import anndata as ad
from scipy.io import mmread
from scipy.sparse import csr_matrix

INPUT_DIR = "scMalignantFinder_input"
PRETRAIN_DIR = "pretrained_model"

# -----------------------------------------------------------------------
# 1. Reconstruir un AnnData a partir de lo exportado desde R (paso 01)
# -----------------------------------------------------------------------
print("Cargando matriz...")
mat = mmread(f"{INPUT_DIR}/matrix.mtx").tocsr()          # genes x celulas
genes = pd.read_csv(f"{INPUT_DIR}/features.tsv", header=None)[0].astype(str).values
barcodes = pd.read_csv(f"{INPUT_DIR}/barcodes.tsv", header=None)[0].astype(str).values
meta = pd.read_csv(f"{INPUT_DIR}/metadata.csv", index_col=0)

adata = ad.AnnData(
    X=csr_matrix(mat.T),                       # celulas x genes (formato AnnData)
    obs=pd.DataFrame(index=barcodes),
    var=pd.DataFrame(index=genes),
)
adata.obs = adata.obs.join(meta)
adata.var_names_make_unique()

print(f"AnnData: {adata.n_obs} celulas x {adata.n_vars} genes")

# -----------------------------------------------------------------------
# 2. Correr scMalignantFinder con el modelo preentrenado
# -----------------------------------------------------------------------
from scMalignantFinder import classifier

model = classifier.scMalignantFinder(
    test_input=adata,
    pretrain_dir=PRETRAIN_DIR,
    norm_type=True,     # aplica sc.pp.normalize_total(target_sum=1e4); pon False si tu X ya esta normalizada
    n_thread=4,
)

model.load()
result_adata = model.predict()

# -----------------------------------------------------------------------
# 3. Inspeccionar y guardar resultados
# -----------------------------------------------------------------------
print(result_adata.obs["scMalignantFinder_prediction"].value_counts())
print(result_adata.obs["malignancy_probability"].describe())

# Si quieres ver el cruce contra tu celltype original (BEDB), ajusta el
# nombre de columna aqui:
CELLTYPE_COL = "CelltypeBEDB"
if CELLTYPE_COL in result_adata.obs.columns:
    print(pd.crosstab(result_adata.obs[CELLTYPE_COL],
                       result_adata.obs["scMalignantFinder_prediction"]))

out = result_adata.obs[["scMalignantFinder_prediction", "malignancy_probability"]]
out.to_csv("scMalignantFinder_results.csv")
result_adata.write("Tumor_scMalignantFinder.h5ad")

print("Guardado: scMalignantFinder_results.csv, Tumor_scMalignantFinder.h5ad")
print("Para unirlo de vuelta al objeto Seurat en R:")
print('  res <- read.csv("scMalignantFinder_results.csv", row.names = 1)')
print('  sObj <- AddMetaData(sObj, res)')
