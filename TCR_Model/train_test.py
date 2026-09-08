import torch
import torch.nn.functional as F
import torch.multiprocessing
torch.multiprocessing.set_sharing_strategy('file_system')

import argparse
import json
import os
import time
import pickle
import random
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold
from torch.utils.tensorboard import SummaryWriter

from Model.Attention import Attention_Gated as Attention
from Model.Attention import Attention_with_Classifier
from Model.network import Classifier_1fc, DimReduction
from utils import eval_metric, get_cam_1d, AverageMeter, print_log

def get_args():
    parser = argparse.ArgumentParser(description='PyTorch MIL Training')

    # path
    parser.add_argument('--name', default='experiment_1', type=str, help='Name of the experiment.')
    parser.add_argument('--data_dir', default='./data/embeddings/', type=str, help='Directory for instance (.npy) data.')
    parser.add_argument('--meta_file', default='./data/metadata.csv', type=str, help='Path to the metadata file.')
    parser.add_argument('--fold_dir', default='./data/predefined_folds/', type=str, help='Directory for pre-defined fold CSVs.')
    parser.add_argument('--log_dir', default='./results/', type=str, help='Root directory for logging results.')
    parser.add_argument('--device', default='cuda:0', type=str, help='Device to use for training (e.g., "cuda:0", "cpu").')
    parser.add_argument('--seed', default=42, type=int, help='Random seed for reproducibility.')

    # train parameters
    parser.add_argument('--EPOCH', default=100, type=int, help='Total number of training epochs.')
    parser.add_argument('--lr', default=1e-4, type=float, help='Initial learning rate.')
    parser.add_argument('--weight_decay', default=1e-4, type=float, help='Weight decay for optimizers.')
    parser.add_argument('--batch_size', default=64, type=int, help='Batch size for training.')
    parser.add_argument('--batch_size_v', default=64, type=int, help='Batch size for validation/testing.')
    parser.add_argument('--grad_clipping', default=5.0, type=float, help='Gradient clipping value.')
    parser.add_argument('--num_workers', default=4, type=int, help='Number of workers for data loading.')

    # early stopping and scheduler
    parser.add_argument('--early_stop', action='store_true', help='Enable early stopping.')
    parser.add_argument('--early_stop_patience', default=20, type=int, help='Epochs to wait for improvement before stopping.')
    parser.add_argument('--scheduler', action='store_true', help='Enable ReduceLROnPlateau scheduler.')
    parser.add_argument('--lr_decay_ratio', default=0.2, type=float, help='Factor by which the learning rate will be reduced.')
    parser.add_argument('--lr_patience', default=10, type=int, help='Patience for learning rate scheduler.')


    # model parameters
    parser.add_argument('--in_chn', default=120, type=int, help='Input feature dimension.')
    parser.add_argument('--mDim', default=512, type=int, help='Dimension of the feature after reduction.')
    parser.add_argument('--num_cls', default=2, type=int, help='Number of classes.')
    parser.add_argument('--droprate', default=0.0, type=float, help='Dropout rate for the first-tier classifier.')
    parser.add_argument('--droprate_2', default=0.0, type=float, help='Dropout rate for the second-tier classifier.')
    parser.add_argument('--numLayer_Res', default=0, type=int, help='Number of residual layers in DimReduction.')

    # pseudobags parameters
    parser.add_argument('--numGroup', default=4, type=int, help='Number of groups to split instances into.')
    parser.add_argument('--total_instance', default=4, type=int, help='Total number of instances to select per group.')
    parser.add_argument('--distill_type', default='MaxS', type=str, choices=['MaxS', 'MaxMinS', 'AFS'], help='Distillation strategy.')

    # loss function
    parser.add_argument('--loss', default='ce', type=str, choices=['ce', 'weighted_ce', 'focal'], help='Type of loss function.')

    return parser.parse_args()

# ==============================================================================
def load_npy_data(subset_df, data_dir):
    """load .npy files based on participant IDs in subset_df"""
    valid_ids, features, labels = [], [], []
    for _, row in subset_df.iterrows():
        pid, lbl = row['participant_id'], row['label']
        fp = os.path.join(data_dir, f"{pid}.npy")
        if os.path.isfile(fp):
            try:
                arr = np.load(fp).astype(np.float32)
                valid_ids.append(pid)
                features.append(torch.from_numpy(arr))
                labels.append(lbl)
            except Exception as e:
                print(f"Warning: Error loading {fp} for participant {pid}: {e}, skipping.")
        else:
            print(f"Warning: File not found for participant {pid} at {fp}, skipping.")
    return (valid_ids, features, np.array(labels))

def load_predefined_folds(params):
    """load data according to predefined folds"""
    df = pd.read_csv(params.meta_file, sep="\t" if params.meta_file.endswith(".tsv") else ",")
    
    test_df = pd.read_csv(os.path.join(params.fold_dir, "test.csv"))
    test_subset = df[df['participant_id'].isin(test_df['participant_id'])]
    test_data = load_npy_data(test_subset, params.data_dir)
    
    fold_datasets = []
    for fold_num in range(1, 6):
        train_ids = pd.read_csv(os.path.join(params.fold_dir, f"train_fold{fold_num}.csv"))['participant_id']
        val_ids = pd.read_csv(os.path.join(params.fold_dir, f"val_fold{fold_num}.csv"))['participant_id']
        
        train_subset = df[df['participant_id'].isin(train_ids)]
        val_subset = df[df['participant_id'].isin(val_ids)]
        
        train_data = load_npy_data(train_subset, params.data_dir)
        val_data = load_npy_data(val_subset, params.data_dir)
        fold_datasets.append((train_data, val_data))
        
    return test_data, fold_datasets

# ==============================================================================
def train_one_epoch(models, optimizers, mDATA_list, loss_fn, params):
    for model in models.values():
        model.train()

    classifier, dimReduction, attention, UClassifier = models['classifier'], models['dimReduction'], models['attention'], models['UClassifier']
    optimizer0, optimizer1 = optimizers['optimizer0'], optimizers['optimizer1']
    
    SlideNames, FeatLists, Label = mDATA_list
    instance_per_group = params.total_instance // params.numGroup
    
    train_loss0 = AverageMeter()
    train_loss1 = AverageMeter()
    
    numSlides = len(SlideNames)
    tIDX = list(range(numSlides))
    random.shuffle(tIDX)

    for i in range(0, numSlides, params.batch_size):
        batch_indices = tIDX[i:i + params.batch_size]
        if not batch_indices: continue

        for slide_idx in batch_indices:
            tfeat = FeatLists[slide_idx].to(params.device)
            tlabel = torch.LongTensor([Label[slide_idx]]).to(params.device)
            
            # --- First-Tier ---
            midFeat = dimReduction(tfeat)
            AA = attention(midFeat, isNorm=False).squeeze(0)

            feat_indices = list(range(tfeat.shape[0]))
            random.shuffle(feat_indices)
            index_chunks = np.array_split(np.array(feat_indices), params.numGroup)
            
            slide_d_feat, slide_sub_preds = [], []
            for chunk in index_chunks:
                idx_tensor = torch.LongTensor(chunk).to(params.device)
                
                tmidFeat = midFeat.index_select(0, idx_tensor)
                tAA = torch.softmax(AA.index_select(0, idx_tensor), dim=0)
                
                tattFeat = torch.einsum('ns,n->s', tmidFeat, tAA).unsqueeze(0)
                tPredict = classifier(tattFeat)
                slide_sub_preds.append(tPredict)
                
                # --- Distillation ---
                with torch.no_grad():
                    patch_pred_logits = get_cam_1d(classifier, torch.einsum('ns,n->ns', tmidFeat, tAA).unsqueeze(0)).squeeze(0)
                    patch_pred_softmax = F.softmax(patch_pred_logits.t(), dim=1)
                    _, sort_idx = torch.sort(patch_pred_softmax[:, 1], descending=True)

                if params.distill_type == 'MaxMinS':
                    top_idx = torch.cat([sort_idx[:instance_per_group], sort_idx[-instance_per_group:]])
                    slide_d_feat.append(tmidFeat.index_select(0, top_idx))
                elif params.distill_type == 'MaxS':
                    slide_d_feat.append(tmidFeat.index_select(0, sort_idx[:instance_per_group]))
                elif params.distill_type == 'AFS':
                    slide_d_feat.append(tattFeat)

            # --- Backward Pass ---
            loss0 = loss_fn(torch.cat(slide_sub_preds), tlabel.repeat(params.numGroup)).mean()
            optimizer0.zero_grad()
            loss0.backward(retain_graph=True)
            for model_name in ['dimReduction', 'attention', 'classifier']:
                 torch.nn.utils.clip_grad_norm_(models[model_name].parameters(), params.grad_clipping)
            
            loss1 = loss_fn(UClassifier(torch.cat(slide_d_feat)), tlabel).mean()
            optimizer1.zero_grad()
            loss1.backward()
            torch.nn.utils.clip_grad_norm_(models['UClassifier'].parameters(), params.grad_clipping)
            
            optimizer0.step()
            optimizer1.step()

            train_loss0.update(loss0.item(), params.numGroup)
            train_loss1.update(loss1.item(), 1)
            
    return train_loss0.avg, train_loss1.avg


def evaluate(models, mDATA_list, loss_fn, params):
    for model in models.values():
        model.eval()

    classifier, dimReduction, attention, UClassifier = models['classifier'], models['dimReduction'], models['attention'], models['UClassifier']
    
    SlideNames, FeatLists, Label = mDATA_list
    instance_per_group = params.total_instance // params.numGroup

    gPred_1, gt_1 = [], []
    val_loss1 = AverageMeter()
    
    with torch.no_grad():
        for i in range(len(SlideNames)):
            tfeat = FeatLists[i].to(params.device)
            tlabel = torch.LongTensor([Label[i]]).to(params.device)

            midFeat = dimReduction(tfeat)
            AA = attention(midFeat, isNorm=False).squeeze(0)

            all_slide_preds = []
            for _ in range(1):
                feat_indices = list(range(tfeat.shape[0]))
                random.shuffle(feat_indices)
                index_chunks = np.array_split(np.array(feat_indices), params.numGroup)

                slide_d_feat = []
                for chunk in index_chunks:
                    idx_tensor = torch.LongTensor(chunk).to(params.device)
                    tmidFeat = midFeat.index_select(0, idx_tensor)
                    tAA = torch.softmax(AA.index_select(0, idx_tensor), dim=0)

                    # Distillation
                    patch_pred_logits = get_cam_1d(classifier, torch.einsum('ns,n->ns', tmidFeat, tAA).unsqueeze(0)).squeeze(0)
                    patch_pred_softmax = F.softmax(patch_pred_logits.t(), dim=1)
                    _, sort_idx = torch.sort(patch_pred_softmax[:, 1], descending=True)
                    
                    if params.distill_type == 'MaxMinS':
                         top_idx = torch.cat([sort_idx[:instance_per_group], sort_idx[-instance_per_group:]])
                         slide_d_feat.append(tmidFeat.index_select(0, top_idx))
                    elif params.distill_type == 'MaxS':
                         slide_d_feat.append(tmidFeat.index_select(0, sort_idx[:instance_per_group]))
                    elif params.distill_type == 'AFS':
                         tattFeat = torch.einsum('ns,n->s', tmidFeat, tAA).unsqueeze(0)
                         slide_d_feat.append(tattFeat)

                gSlidePred = UClassifier(torch.cat(slide_d_feat))
                all_slide_preds.append(F.softmax(gSlidePred, dim=1))
            
            mean_pred = torch.mean(torch.cat(all_slide_preds), dim=0, keepdim=True)
            gPred_1.append(mean_pred)
            gt_1.append(tlabel)

            val_loss1.update(F.nll_loss(torch.log(mean_pred), tlabel).item(), 1)

    gPred_1 = torch.cat(gPred_1)[:, 1].cpu().numpy()
    gt_1 = torch.cat(gt_1).cpu().numpy()
    
    auc, pr_auc = eval_metric(gPred_1, gt_1)[-2:]
    prediction_df = pd.DataFrame({"participant_id": SlideNames, "label": gt_1, "prediction": gPred_1})

    return auc, pr_auc, val_loss1.avg, prediction_df


def get_loss_fn(params, train_labels=None):
    if params.loss == 'weighted_ce' or params.loss == 'focal':
        neg_count = np.sum(1 - train_labels)
        pos_count = np.sum(train_labels)
        
        if neg_count == 0 or pos_count == 0:
            print("Warning: One class is missing in training data. Using equal weights.")
            weights = torch.tensor([1.0, 1.0], device=params.device)
        else:
            total = len(train_labels)
            weights = torch.tensor([total / (2 * neg_count), total / (2 * pos_count)], device=params.device, dtype=torch.float)
        print(f"Using class weights: {weights.tolist()}")

        if params.loss == 'focal':
            from Model.FocalLoss import FocalLoss 
            return FocalLoss(alpha=1, gamma=2, weight=weights).to(params.device)
        else: # weighted_ce
            return torch.nn.CrossEntropyLoss(weight=weights, reduction='none').to(params.device)
    else: # ce
        return torch.nn.CrossEntropyLoss(reduction='none').to(params.device)


# ==============================================================================
def main():
    params = get_args()

    torch.manual_seed(params.seed)
    torch.cuda.manual_seed_all(params.seed)
    np.random.seed(params.seed)
    random.seed(params.seed)
    
    log_root = os.path.join(params.log_dir, params.name)
    run_dir = os.path.join(log_root, time.strftime("%Y%m%d-%H%M%S"))
    os.makedirs(run_dir, exist_ok=True)
    log_file = open(os.path.join(run_dir, 'log.txt'), 'a')
    with open(os.path.join(run_dir, 'params.json'), 'w') as f:
        json.dump(vars(params), f, indent=4)
    writer = SummaryWriter(os.path.join(run_dir, 'tensorboard'))

    print_log(f"Experiment started: {params.name}", log_file)
    print_log(f"Results will be saved in: {run_dir}", log_file)

    test_data, all_folds = load_predefined_folds(params)

    results = {'val_auc': [], 'test_auc': [], 'val_prauc': [], 'test_prauc': []}
    all_val_preds, all_test_preds = [], []

    for fold_idx, (train_data, val_data) in enumerate(all_folds, 1):
        print_log(f"\n===== Starting Fold {fold_idx}/5 =====", log_file)
        fold_run_dir = os.path.join(run_dir, f'fold_{fold_idx}')
        os.makedirs(fold_run_dir, exist_ok=True)

        models = {
            'classifier': Classifier_1fc(params.mDim, params.num_cls, params.droprate).to(params.device),
            'attention': Attention(params.mDim).to(params.device),
            'dimReduction': DimReduction(params.in_chn, params.mDim, numLayer_Res=params.numLayer_Res).to(params.device),
            'UClassifier': Attention_with_Classifier(L=params.mDim, num_cls=params.num_cls, droprate=params.droprate_2).to(params.device)
        }
        
        trainable_params0 = list(models['classifier'].parameters()) + list(models['attention'].parameters()) + list(models['dimReduction'].parameters())
        optimizers = {
            'optimizer0': torch.optim.Adam(trainable_params0, lr=params.lr, weight_decay=params.weight_decay),
            'optimizer1': torch.optim.Adam(models['UClassifier'].parameters(), lr=params.lr, weight_decay=params.weight_decay)
        }
        
        loss_fn = get_loss_fn(params, train_labels=train_data[2])

        schedulers = {}
        if params.scheduler:
            schedulers['scheduler0'] = torch.optim.lr_scheduler.ReduceLROnPlateau(optimizers['optimizer0'], 'max', factor=params.lr_decay_ratio, patience=params.lr_patience)
            schedulers['scheduler1'] = torch.optim.lr_scheduler.ReduceLROnPlateau(optimizers['optimizer1'], 'max', factor=params.lr_decay_ratio, patience=params.lr_patience)

        best_val_auc, best_epoch, no_improve_count = 0, -1, 0
        best_test_auc, best_val_prauc, best_test_prauc = 0, 0, 0

        for epoch in range(params.EPOCH):
            print_log(f"--- Epoch {epoch+1}/{params.EPOCH}, LR: {optimizers['optimizer0'].param_groups[0]['lr']:.2e} ---", log_file)
            
            loss0, loss1 = train_one_epoch(models, optimizers, train_data, loss_fn, params)
            print_log(f"  Train Loss: Tier1={loss0:.4f}, Tier2={loss1:.4f}", log_file)
            
            val_auc, val_prauc, val_loss, val_preds = evaluate(models, val_data, loss_fn, params)
            print_log(f"  Validation: AUC={val_auc:.4f}, PR-AUC={val_prauc:.4f}, Loss={val_loss:.4f}", log_file)
            
            if params.scheduler:
                schedulers['scheduler0'].step(val_auc)
                schedulers['scheduler1'].step(val_auc)


            if val_auc > best_val_auc:
                best_val_auc = val_auc
                best_val_prauc = val_prauc
                best_epoch = epoch
                no_improve_count = 0
                

                test_auc, test_prauc, _, test_preds = evaluate(models, test_data, loss_fn, params)
                best_test_auc = test_auc
                best_test_prauc = test_prauc

                torch.save({name: model.state_dict() for name, model in models.items()}, os.path.join(fold_run_dir, 'best_model.pth'))
                best_val_preds_fold = val_preds.assign(fold=fold_idx)
                best_test_preds_fold = test_preds.assign(fold=fold_idx)
                print_log(f"  * New Best Model Found: Test AUC={test_auc:.4f}, Test PR-AUC={test_prauc:.4f}", log_file)
            else:
                no_improve_count += 1
            
            if params.early_stop and no_improve_count >= params.early_stop_patience:
                print_log(f"Early stopping triggered at epoch {epoch+1}.", log_file)
                break

        results['val_auc'].append(best_val_auc)
        results['test_auc'].append(best_test_auc)
        results['val_prauc'].append(best_val_prauc)
        results['test_prauc'].append(best_test_prauc)
        all_val_preds.append(best_val_preds_fold)
        all_test_preds.append(best_test_preds_fold)

    results['val_auc'].append(np.mean(results['val_auc']))
    results['test_auc'].append(np.mean(results['test_auc']))
    results['val_prauc'].append(np.mean(results['val_prauc']))
    results['test_prauc'].append(np.mean(results['test_prauc']))
    
    metric_df = pd.DataFrame(results, index=[f'Fold {i}' for i in range(1, 6)] + ['Mean'])
    metric_df.to_csv(os.path.join(run_dir, 'AUC_metric.tsv'), sep='\t')
    print_log("\n===== Final Results =====", log_file)
    print_log(metric_df.to_string(), log_file)

    pd.concat(all_val_preds).to_csv(os.path.join(run_dir, 'validation_prediciton.csv'), index=False)
    pd.concat(all_test_preds).to_csv(os.path.join(run_dir, 'test_cv_prediciton.csv'), index=False)
    
    log_file.close()

if __name__ == "__main__":
    main()