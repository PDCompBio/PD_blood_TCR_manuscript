import os
import torch
import numpy as np
import pandas as pd
from pathlib import Path
from torch.utils.data import Dataset
from sklearn.preprocessing import StandardScaler

class NPY_MIL_Dataset(Dataset):
    def __init__(self, 
                 meta_file, 
                 data_root, 
                 genomic_csv,
                 label_col='label', 
                 mode='multimodel',
                 model_type='multimodel',
                 use_cache=False):
        """
        Dataset for TCR (npy) and genomic (csv) features.
        """
        self.mode = mode
        self.mode_type = model_type
        self.label_col = label_col
        self.use_cache = use_cache
        self.feature_cache = {}

        if meta_file.endswith(".csv"):
            self.metadata = pd.read_csv(meta_file)
        else:
            self.metadata = pd.read_csv(meta_file, sep="\t")
        
        # Process Genomic Data
        if mode in ['multimodel', 'omic']:
            genomic_df = pd.read_csv(genomic_csv)
            genomic_df.rename(columns={'sample_id': 'participant_id'}, inplace=True)
            
            self.full_df = pd.merge(self.metadata, genomic_df, on=['participant_id', 'label'], how='inner')

            feature_columns = genomic_df.columns[2:].tolist()
            self.genomic_cols = feature_columns
            
            scaler = StandardScaler()
            features = self.full_df[feature_columns].values
            scaled_features = scaler.fit_transform(features.T).T
            self.full_df[feature_columns] = scaled_features
            
            self.genomic_features = torch.tensor(
                self.full_df[self.genomic_cols].values, 
                dtype=torch.float32
            )
            self.omic_input_dim = self.genomic_features.shape[1]
        else:
            self.full_df = self.metadata
            self.genomic_features = None
            self.omic_input_dim = 0

        self.full_df['feature_path'] = self.full_df['participant_id'].apply(
            lambda x: os.path.join(data_root, f"{x}.npy")
        )

    def get_genomic_dim(self):
        return self.omic_input_dim

    def __len__(self):
        return len(self.full_df)
    
    def __getitem__(self, idx):
        row = self.full_df.iloc[idx]
        path = row['feature_path']
        patient_id = row['participant_id']

        if self.mode_type != 'omic_only':
            if self.use_cache and path in self.feature_cache:
                path_feature = self.feature_cache[path]
            else:
                path_feature = torch.from_numpy(np.load(path)).float()
                if self.use_cache:
                    self.feature_cache[path] = path_feature
        else:
            path_feature = torch.zeros(1, 1)

        if self.mode in ['multimodel', 'omic']:
            genomic_feature = self.genomic_features[idx]
        else:
            genomic_feature = torch.zeros(100) 
        label = torch.tensor(row[self.label_col], dtype=torch.long)
        
        return patient_id, path_feature, genomic_feature, label

class Subset(Dataset):
    """
    Basic subset wrapper.
    """
    def __init__(self, dataset, indices):
        self.dataset = dataset
        self.indices = indices
        
    def __len__(self):
        return len(self.indices)
    
    def __getitem__(self, idx):
        return self.dataset[self.indices[idx]]

class FoldManager:
    def __init__(self, params):
        self.params = params
        self.full_dataset = NPY_MIL_Dataset(
            meta_file=params.meta_dir,
            data_root=params.sample_dir,
            genomic_csv=params.genomic_csv,
            label_col='label',
            mode=params.mode,
            model_type=getattr(params, 'model_type', 'multimodel')
        )

        test_df = pd.read_csv(os.path.join(params.fold_dir, "test.csv"))
        self.test_ids = set(test_df['participant_id'].tolist())
    
    def _get_subset_by_ids(self, ids):
        mask = self.full_dataset.full_df['participant_id'].isin(ids)
        indices = np.where(mask)[0]
        return Subset(self.full_dataset, indices)

    def get_folds(self):
        """
        Generates 5-fold cross-validation subsets.
        """
        test_subset = self._get_subset_by_ids(self.test_ids)
        
        fold_datasets = []
        for fold_num in range(1, 6):
            train_ids = pd.read_csv(os.path.join(self.params.fold_dir, f"train_fold{fold_num}.csv"))['participant_id']
            val_ids = pd.read_csv(os.path.join(self.params.fold_dir, f"val_fold{fold_num}.csv"))['participant_id']
            
            fold_datasets.append((
                self._get_subset_by_ids(train_ids),
                self._get_subset_by_ids(val_ids)
            ))
        
        return test_subset, fold_datasets

def mil_collate_fn(batch):
    patient_ids = [item[0] for item in batch]
    path_features = [item[1] for item in batch] # Keep as list for variable N patches
    genomic_features = torch.stack([item[2] for item in batch])
    labels = torch.stack([item[3] for item in batch])
    
    return {
        'patient_ids': patient_ids,
        'path_features': path_features,
        'omic_features': genomic_features,
        'labels': labels
    }