#!/user/bin/python3

from pathlib import Path
import os
import sys
import random
import scanpy as sc
import numpy as np
import pandas as pd
import anndata as ad
from scipy.sparse import csr_matrix
import warnings
import scvi
from sklearn.ensemble import RandomForestClassifier
from sklearn.neighbors import KNeighborsClassifier
from classify_utils import *
from pathlib import Path
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import train_test_split
from sklearn.metrics import accuracy_score, classification_report, confusion_matrix, roc_curve, auc
from sklearn.preprocessing import label_binarize
import matplotlib.pyplot as plt
import seaborn as sns
import json
import argparse
import os
import json
from types import SimpleNamespace
import warnings
# silence warnings
warnings.filterwarnings("ignore")

# Function to parse command line arguments
# Pipeline assets, relative to this script (bin/../assets)
ASSETS_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "assets")


def parse_arguments():
    parser = argparse.ArgumentParser(description="Classify cells given 1 ref and 1 query")
    parser.add_argument('--query_path', type=str, default="")
    parser.add_argument('--ref_path', type=str, required=True, help="reference h5ad (the old nextflow_eval_pipeline/refs default no longer exists; classify_scvi/main.nf always passes it)") #nargs ="+")
    parser.add_argument('--cutoff', type=float, default=0, help="Cutoff probability for classification, else cell will be assigned unknown")
    parser.add_argument('--classifier', type=str, default="rf", choices=["rf", "knn"], help="classifier fit on the scVI embeddings")
    parser.add_argument('--n_neighbors', type=int, default=15, help="neighbors for the knn classifier")
    parser.add_argument('--ref_keys', type=str, nargs="+", default=["subclass_cell_type","class_cell_type"], help="levels of granularity to classify corresponding to column names of rename_cells file")
    parser.add_argument('--mapping_file', type=str, default=os.path.join(ASSETS_DIR, "rename_cells_mus_musculus.tsv"), help="cell type taxonomy mapping file")
    parser.add_argument('--subclassmerged', action='store_true', help="also write the subclassmerged level (subclass, with B cell, T cell, macrophage and myeloid cell merged into leukocyte (CL:0000738) and the vascular subclasses into brain vascular cell (CL:4023072); microglia and deep layer types keep their own labels)")
    if __name__ == "__main__":
        known_args = parser.parse_args()
        return known_args

    
    
def main():
    SEED = 42
    random.seed(SEED)         # For `random`
    np.random.seed(SEED)      # For `numpy`
    # For `torch`'
    scvi.settings.seed = SEED # For `scvi`
    # Parse command line arguments
    args = parse_arguments()

    # Set variables from arguments
    query_path = args.query_path
    ref_path = args.ref_path
    cutoff = args.cutoff
    ref_keys = args.ref_keys
    mapping_df = pd.read_csv(args.mapping_file, sep='\t')

    # Load query and reference datasets
    query_h5ad = sc.read_h5ad(query_path)
    query_name = os.path.basename(query_path).replace(".h5ad", "")
    ref = ad.read_h5ad(ref_path, backed="r")

    # Fit a classifier to the reference scvi embeddings and cell type annotations
    # Training on the subclass level of granularity
    rename_cell_type = ref_keys[0]
    if args.classifier == "knn":
        clf = KNeighborsClassifier(n_neighbors=args.n_neighbors, weights='distance')
    else:
        clf = RandomForestClassifier(class_weight='balanced', random_state=SEED)
    clf.fit(ref.obsm["scvi"], ref.obs[rename_cell_type].values)

    # Predict cell type using embeddings generated from scvi model
    probs = clf.predict_proba(query_h5ad.obsm["scvi"])
    prob_df = pd.DataFrame(probs, columns=clf.classes_)


    query = query_h5ad.obs
    # Classify cells based on probability cutoff and aggregate results at different levels of granularity
    query = classify_cells(query, cutoff, prob_df, ref_keys=ref_keys, mapping_df=mapping_df)
    
    # map to ontology terms at each level
    for key in ref_keys:
        mapping = dict(mapping_df[[key, f"{key}_uri"]].drop_duplicates().values)
        query[f"{key}_ontology_term_id"] = query[key].map(mapping)
        query[f"{key}_uri"] = f"http://purl.obolibrary.org/obo/" + query[f"{key}_ontology_term_id"].str.replace(":","_")
        # drop original ontology term id column
        query.drop(columns=[f"{key}_ontology_term_id"], inplace=True)
    
        columns_to_keep = ["sample_id", "cell_id"] + [key] + [f"{key}_uri"]
        filtered_obs = query[columns_to_keep]
        # rename columns
        filtered_obs.rename(columns={key: "cell_type",
                                     f"{key}_uri": "cell_type_uri"}, inplace=True)
        filtered_obs.to_csv(f"{query_name}_{key}.tsv", sep="\t", index=False)

    if args.subclassmerged:
        query = add_subclassmerged(query, mapping_df)
        out = query[["sample_id", "cell_id", SUBCLASSMERGED_KEY, f"{SUBCLASSMERGED_KEY}_uri"]].rename(
            columns={SUBCLASSMERGED_KEY: "cell_type", f"{SUBCLASSMERGED_KEY}_uri": "cell_type_uri"})
        out.to_csv(f"{query_name}_{SUBCLASSMERGED_KEY}.tsv", sep="\t", index=False)

if __name__ == "__main__":
    main()
    
