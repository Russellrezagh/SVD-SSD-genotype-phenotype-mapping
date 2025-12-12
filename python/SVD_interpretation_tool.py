import numpy as np
import pandas as pd
import os
import matplotlib.pyplot as plt
import seaborn as sns
import random



def get_best_rank(s, variance_threshold=0.95):
    
    """
    Determine the best rank(optimal dimension) based on cumulative explained variance.

    Parameters:
        s: 1D array of singular values.
        variance_threshold: Threshold is between 0 and 1 for cumulative explained variance.
    
    Returns:
        best_rank: The smallest number of singular values required to reach the threshold.
        cumulative: The cumulative explained variance for each component.
    """
    squared = s ** 2
    total_variance = squared.sum()
    cumulative = np.cumsum(squared) / total_variance
    best_rank = np.searchsorted(cumulative, variance_threshold) + 1  # +1 converts index to count
    return best_rank, cumulative

def compute_reconstruction_metrics(X, X_reconstructed):
    """
    Compute overall reconstruction error metrics.

    Parameters:
        X: Original fitness matrix.
        X_reconstructed: Reconstructed fitness matrix.
    
    Returns:
        mse: Mean squared error.
        r2: 1 - SSE/SST.
    """
    error = X - X_reconstructed
    mse = np.mean(error ** 2)
    sse = np.sum(error ** 2)
    sst = np.sum((X - np.mean(X)) ** 2)
    r2 = 1 - sse / sst if sst != 0 else 1.0
    return mse, r2

def compute_per_environment_r2(original, reconstructed, env_names):
    """
    Compute the R² value for each environment (each column represents each environment).

    Parameters:
        original: Original Fitness matrix.
        reconstructed: Reconstructed Fitness matrix.
        env_names: List of environment (column) names.
    
    Returns:
        r2_dict: Mapping from each environment to its R² value.
    """
    r2_dict = {}
    for i, col in enumerate(env_names):
        orig = original[:, i]
        pred = reconstructed[:, i]
        sse = np.sum((orig - pred) ** 2)
        sst = np.sum((orig - np.mean(orig)) ** 2)
        r2 = 1 - sse / sst if sst != 0 else 1.0
        r2_dict[col] = r2
    return r2_dict

class FitnessSVDResult:
    def __init__(self, reconstructed_df, best_rank, reconstruction_mse, reconstruction_r2,
                 reconstruction_r2_by_env, cumulative_explained, U, s, Vh,
                 loadings_train_mutants=None, loadings_train_conditions=None):  

        self.reconstructed_df = reconstructed_df
        self.best_rank = best_rank
        self.reconstruction_mse = reconstruction_mse
        self.reconstruction_r2 = reconstruction_r2
        self.reconstruction_r2_by_env = reconstruction_r2_by_env
        self.cumulative_explained = cumulative_explained
        self.U = U
        self.s = s
        self.Vh = Vh
        self.loadings_train_mutants = loadings_train_mutants  # Store as DataFrame
        self.loadings_train_conditions = loadings_train_conditions  # Store as DataFrame

    def __repr__(self):
        return (f"FitnessSVDResult(best_rank={self.best_rank}, "
                f"reconstruction_mse={self.reconstruction_mse:.4g}, "
                f"reconstruction_r2={self.reconstruction_r2:.4g})")


def compute_fitness_svd(df, barcode_column='barcode', full_matrices=False, variance_threshold=0.95):
    """
    Compute SVD for fitness matrix, automatically selecting the best rank based on variance_threshold.
    The SVD is performed on the environment columns only. The data is then reconstructed using the truncated SVD.

    Parameters:
        df: Input Fitness matrix as a dataFrame with one barcode column and environment columns.
        barcode_column: Name of the barcode column to exclude from SVD.
        full_matrices: If True, compute full SVD; if False, compute reduced SVD.
        variance_threshold: The threshold (e.g., in this case, 0.95) to automatically select the rank.
    
    Returns:
        FitnessSVDResult: An object containing:
            - reconstructed_df: DataFrame with predicted fitness values.
            - best_rank: The automatically selected number of dimensions(optimal dimension).
            - reconstruction_mse: Overall MSE.
            - reconstruction_r2: Overall R².
            - reconstruction_r2_by_env: Per-environment R².
            - cumulative_explained: Cumulative explained variance.
            - U, s, Vh: The truncated SVD components.
    """
    # Extract the barcode column and the environment data.
    barcodes = df[barcode_column].copy()
    env_df = df.drop(columns=[barcode_column])
    env_names = env_df.columns.tolist()
    X = env_df.values

    # Compute the full SVD.
    U_full, s_full, Vh_full = np.linalg.svd(X, full_matrices=full_matrices)

    # Automatically select the best rank based on the variance threshold.
    chosen_rank, cumulative = get_best_rank(s_full, variance_threshold)  # Get best rank based on full variance
    full_cumulative_explained = np.cumsum(s_full ** 2) / np.sum(s_full ** 2)  # Compute full cumulative variance

    # Truncate the SVD components.
    U_trunc = U_full[:, :chosen_rank]
    s_trunc = s_full[:chosen_rank]
    Vh_trunc = Vh_full[:chosen_rank, :]

    # Reconstruct the fitness data using the truncated SVD.
    X_reconstructed = U_trunc @ np.diag(s_trunc) @ Vh_trunc

    # Compute overall and per-environment reconstruction metrics.
    mse, r2 = compute_reconstruction_metrics(X, X_reconstructed)
    r2_by_env = compute_per_environment_r2(X, X_reconstructed, env_names)

    # Build the reconstructed DataFrame and insert the barcode column.
    reconstructed_df = pd.DataFrame(X_reconstructed, columns=env_names, index=df.index)
    reconstructed_df.insert(0, barcode_column, barcodes)
    
    # Compute Loadings for Training Mutants and Conditions
    loadings_train_mutants = np.dot(U_trunc, np.diag(np.sqrt(s_trunc)))  # Mutant loadings
    loadings_train_conditions = np.dot(Vh_trunc.T, np.diag(np.sqrt(s_trunc)))  # Environment loadings

    # Convert loadings to DataFrames with labels
    mutant_labels = df[barcode_column].values  # Get barcode labels
    condition_labels = env_names  # Get environment labels

    loadings_train_mutants_df = pd.DataFrame(loadings_train_mutants, index=mutant_labels, 
                                               columns=[f"PC{i+1}" for i in range(chosen_rank)])

    loadings_train_conditions_df = pd.DataFrame(loadings_train_conditions, index=condition_labels, 
                                                columns=[f"PC{i+1}" for i in range(chosen_rank)])


    return FitnessSVDResult(
    reconstructed_df=reconstructed_df,
    best_rank=chosen_rank,
    reconstruction_mse=mse,
    reconstruction_r2=r2,
    reconstruction_r2_by_env=r2_by_env,
    cumulative_explained=full_cumulative_explained,
    U=U_trunc,
    s=s_trunc,
    Vh=Vh_trunc,
    loadings_train_mutants=loadings_train_mutants_df,  # Now a labeled DataFrame
    loadings_train_conditions=loadings_train_conditions_df  # Now a labeled DataFrame
)


#Randomly picking different numbers of environments for SVD
def svd_sampling_loop(
    df_fitness,
    compute_fitness_svd,
    *,
    barcode_column="barcode",
    env_columns=None,
    n_env_start=1,
    n_env_end=12,
    iterations=100,
    variance_threshold=0.95,
    full_matrices=False,
    random_seed=4455,
    save_csv_path=None,
):
   
    if random_seed is not None:
        random.seed(random_seed)

   
    env_columns = env_columns or [c for c in df_fitness.columns if c != barcode_column]

    results_list = []
    for n_env in range(n_env_start, n_env_end + 1):
        for iteration in range(iterations):
            chosen_envs = random.sample(env_columns, n_env)
            sub_df = df_fitness[[barcode_column] + chosen_envs].copy()

            svd_result = compute_fitness_svd(
                sub_df,
                barcode_column=barcode_column,
                full_matrices=full_matrices,
                variance_threshold=variance_threshold,
            )

            results_list.append({
                "n_env": n_env,
                "iteration": iteration,
                "environments_used": chosen_envs,
                "best_rank": svd_result.best_rank,
                "reconstruction_mse": svd_result.reconstruction_mse,
                "reconstruction_r2": svd_result.reconstruction_r2,
            })

    results_df = pd.DataFrame(results_list)

    if save_csv_path:
        os.makedirs(os.path.dirname(save_csv_path), exist_ok=True)
        results_df.to_csv(save_csv_path, index=False)

    return results_df


#Randomly picking different numbers of mutants for SVD
def svd_sampling_by_barcodes(
    df_fitness,
    compute_fitness_svd,
    *,
    barcode_column="barcode",
    n_barcodes_list=None,
    iterations=100,
    variance_threshold=0.95,
    full_matrices=False,
    random_seed=4455,
    n_env=12,          
    save_csv_path=None):
    
    if random_seed is not None:
        random.seed(random_seed)

    # use all non-barcode columns as environments
    env_columns = [c for c in df_fitness.columns if c != barcode_column]
    if n_env is not None and len(env_columns) != n_env:
        raise ValueError(f"Expected exactly {n_env} environment columns, found {len(env_columns)}.")

    # unique barcodes (order-preserving)
    unique_barcodes = list(dict.fromkeys(df_fitness[barcode_column].tolist()))
    n_available = len(unique_barcodes)

    # default list (your original)
    if n_barcodes_list is None:
        n_barcodes_list = [
            1, 5, 10, 20, 30, 40, 50, 60, 70, 80,
            90, 100, 110, 120, 130, 140, 150, 160,
            170, 180, 190, 200, 210, 220, 300, 400, 500, 600, 700
        ]

    results_list = []
    for n_bcs in n_barcodes_list:
        if n_bcs > n_available:
            continue  # skip sizes larger than available barcodes
        for iteration in range(iterations):
            chosen_barcodes = random.sample(unique_barcodes, n_bcs)
            sub_df = df_fitness[df_fitness[barcode_column].isin(chosen_barcodes)][[barcode_column] + env_columns].copy()

            svd_result = compute_fitness_svd(
                sub_df,
                barcode_column=barcode_column,
                full_matrices=full_matrices,
                variance_threshold=variance_threshold,
            )

            results_list.append({
                "n_barcodes": n_bcs,
                "iteration": iteration,
                "barcodes_used": chosen_barcodes,
                "best_rank": svd_result.best_rank,
                "reconstruction_mse": svd_result.reconstruction_mse,
                "reconstruction_r2": svd_result.reconstruction_r2,
                "r2_by_env": getattr(svd_result, "reconstruction_r2_by_env", None),
            })

    results_df = pd.DataFrame(results_list)

    if save_csv_path:
        os.makedirs(os.path.dirname(save_csv_path), exist_ok=True)
        results_df.to_csv(save_csv_path, index=False)

    return results_df
