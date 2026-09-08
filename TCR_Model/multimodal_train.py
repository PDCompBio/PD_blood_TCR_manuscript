import torch
import torch.nn.functional as F
import torch.multiprocessing
torch.multiprocessing.set_sharing_strategy('file_system')

import argparse
import json
import os
import time
import random
import numpy as np
import pandas as pd
from torch.utils.data import DataLoader
from torch.utils.tensorboard import SummaryWriter

from datasets.tcr_rna_loader import FoldManager, mil_collate_fn
from Model.Multimodal_model import TCRModel
from Model.RNA_model import SNN
from utils import eval_metric, AverageMeter, print_log

def get_args():
    parser = argparse.ArgumentParser(description='Multimodal MIL Training')

    # path
    parser.add_argument('--name', default='experiment_1', type=str, help='Name of the experiment.')
    parser.add_argument('--fold_dir', required=True, type=str, help='Directory for pre-defined fold CSVs.')
    parser.add_argument('--log_dir', default='./results/', type=str, help='Root directory for logging results.')
    parser.add_argument('--tcr_data_dir', required=True, type=str, help='Directory for TCR instance (.npy) data.')
    parser.add_argument('--genomic_csv', required=True, type=str, help='Path to the genomic data CSV.')
    parser.add_argument('--device', default='cuda:0', type=str, help='Device for training.')
    parser.add_argument('--seed', default=42, type=int, help='Random seed for reproducibility.')

    # train parameter
    parser.add_argument('--EPOCH', default=100, type=int, help='Total number of training epochs.')
    parser.add_argument('--lr', default=1e-4, type=float, help='Initial learning rate.')
    parser.add_argument('--weight_decay', default=1e-4, type=float, help='Weight decay for optimizers.')
    parser.add_argument('--batch_size', default=16, type=int, help='Batch size.')
    parser.add_argument('--grad_clipping', default=5.0, type=float, help='Gradient clipping value.')
    parser.add_argument('--num_workers', default=4, type=int, help='Number of workers for DataLoader.')
    parser.add_argument('--cv_folds', nargs='+', type=int, default=[0, 1, 2, 3, 4], help='Which folds to train.')

    # Scheduler
    parser.add_argument('--scheduler', action='store_true', help='Enable ReduceLROnPlateau scheduler.')
    parser.add_argument('--lr_decay_ratio', default=0.2, type=float, help='LR reduction factor.')
    parser.add_argument('--lr_patience', default=15, type=int, help='Patience for LR scheduler.')
    parser.add_argument('--early_stop', action='store_true', help='Enable early stopping.')
    parser.add_argument('--early_stop_patience', default=25, type=int, help='Patience for early stopping.')

    # Model 
    parser.add_argument('--model_type', default='multimodel', type=str, choices=['TCR_only', 'omic_only', 'multimodel'], help='Type of model to train.')
    parser.add_argument('--rna_model', default='SNN', type=str, choices=['SNN', 'resnet'], help='Architecture for the RNA branch.')
    parser.add_argument('--mDim', default=256, type=int, help='Internal feature dimension.')
    parser.add_argument('--droprate', default=0.0, type=float, help='Dropout rate for the first-tier classifier.')
    parser.add_argument('--droprate_2', default=0.0, type=float, help='Dropout rate for the second-tier/final classifier.')
    parser.add_argument('--num_cls', default=2, type=int, help='Number of classes.')

    parser.add_argument('--numGroup', default=4, type=int, help='Number of instance groups for DTFD.')
    parser.add_argument('--instance_per_group', default=1, type=int, help='Number of instances to select per group.')
    parser.add_argument('--distill_type', default='MaxS', type=str, choices=['MaxS', 'MaxMinS', 'AFS'], help='Instance selection strategy.')

    return parser.parse_args()

def train_epoch(model, dataloader, optimizers, loss_fn, params, epoch, f_log):
    """Trains the model for one epoch."""
    model.train()
    train_loss0 = AverageMeter()
    train_loss1 = AverageMeter()
    
    optimizer0, optimizer1 = optimizers

    for batch_idx, batch in enumerate(dataloader):
        labels = batch['labels'].to(params.device)
        omic_features = batch['omic_features'].to(params.device)

        if params.model_type == "omic_only":
            logits = model(omic_features)
            loss = loss_fn(logits, labels).mean()
            optimizer1.zero_grad()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), params.grad_clipping)
            optimizer1.step()
            train_loss1.update(loss.item(), labels.size(0))
        
        else: # TCR_only or multimodel
            tcr_features_list = batch['path_features']
            for i in range(len(tcr_features_list)):
                tcr_feat = tcr_features_list[i].to(params.device)
                p_label = labels[i].unsqueeze(0)
                omic_feat = omic_features[i].unsqueeze(0)

                # First-Tier
                num_tcr = tcr_feat.shape[0]
                indices = torch.randperm(num_tcr)
                index_chunks = torch.tensor_split(indices, params.numGroup)
                
                sub_preds, pseudo_feats = [], []
                for chunk in index_chunks:
                    sub_feat_group = tcr_feat[chunk, :]
                    tPredict, tmidFeat, tattFeats, tattFeat_tensor = model.forward_subgroup(sub_feat_group)
                    sub_preds.append(tPredict)
                    
                    # Instance Selection 
                    cam_logits = model.get_cam(tattFeats.unsqueeze(0))
                    selected_idx = model.select_instances(cam_logits, params.instance_per_group, params.distill_type)
                    
                    if params.distill_type == "AFS":
                        pseudo_feats.append(tattFeat_tensor)
                    else:
                        pseudo_feats.append(tmidFeat.index_select(0, selected_idx))

                loss0 = loss_fn(torch.cat(sub_preds), p_label.repeat(params.numGroup)).mean()
                optimizer0.zero_grad()
                loss0.backward(retain_graph=True)
                
                pseudo_feats_cat = torch.cat(pseudo_feats, dim=0)
                if params.model_type == "TCR_only":
                    gSlidePred = model.attCls(pseudo_feats_cat)
                else: # multimodel
                    gSlidePred = model.attCls(x=pseudo_feats_cat, omics=omic_feat)

                loss1 = loss_fn(gSlidePred, p_label).mean()
                optimizer1.zero_grad()
                loss1.backward(retain_graph=True)
                
                # Optimizer
                torch.nn.utils.clip_grad_norm_(model.parameters(), params.grad_clipping)
                optimizer0.step()
                optimizer1.step()

                train_loss0.update(loss0.item(), params.numGroup)
                train_loss1.update(loss1.item(), 1)

    log_str = f"  Epoch {epoch+1} Train Loss: Tier1={train_loss0.avg:.4f}, Tier2={train_loss1.avg:.4f}"
    if params.model_type == "omic_only":
        log_str = f"  Epoch {epoch+1} Train Loss: {train_loss1.avg:.4f}"
    print_log(log_str, f_log)
    return train_loss0.avg, train_loss1.avg


def evaluate(model, dataloader, criterion, params, epoch, f_log):
    """Evaluates the model on a given dataset."""
    model.eval()
    test_loss1 = AverageMeter()
    all_preds, all_labels, all_ids = [], [], []

    with torch.no_grad():
        for batch in dataloader:
            labels = batch['labels'].to(params.device)
            omic_features = batch['omic_features'].to(params.device)
            tcr_features_list = batch['path_features']
            patient_ids = batch['patient_ids']

            all_labels.extend(labels.cpu().numpy())
            all_ids.extend(patient_ids)

            if params.model_type == "omic_only":
                logits = model(omic_features)
                loss = criterion(logits, labels).mean()
                test_loss1.update(loss.item(), labels.size(0))
                all_preds.extend(F.softmax(logits, dim=1)[:, 1].cpu().numpy())
            
            else: # TCR_only or multimodel
                for i in range(len(tcr_features_list)):
                    tcr_feat = tcr_features_list[i].to(params.device)
                    p_label = labels[i].unsqueeze(0)
                    omic_feat = omic_features[i].unsqueeze(0)

                    num_tcr = tcr_feat.shape[0]
                    indices = torch.randperm(num_tcr)
                    index_chunks = torch.tensor_split(indices, params.numGroup)
                    
                    pseudo_feats = []
                    for chunk in index_chunks:
                        sub_feat = tcr_feat[chunk, :]
                        _, tmidFeat, tattFeats, tattFeat_tensor = model.forward_subgroup(sub_feat)
                        cam_logits = model.get_cam(tattFeats.unsqueeze(0))
                        selected_idx = model.select_instances(cam_logits, params.instance_per_group, params.distill_type)
                        
                        if params.distill_type == "AFS":
                            pseudo_feats.append(tattFeat_tensor)
                        else:
                            pseudo_feats.append(tmidFeat.index_select(0, selected_idx))
                    
                    pseudo_feats_cat = torch.cat(pseudo_feats, dim=0)
                    if params.model_type == "TCR_only":
                        gSlidePred = model.attCls(pseudo_feats_cat)
                    else: # multimodel
                        gSlidePred = model.attCls(x=pseudo_feats_cat, omics=omic_feat)
                    
                    loss = criterion(gSlidePred, p_label).mean()
                    test_loss1.update(loss.item(), 1)
                    all_preds.append(F.softmax(gSlidePred, dim=1)[0, 1].item())
    
    all_labels, all_preds = np.array(all_labels), np.array(all_preds)
    macc, mprec, mrecal, mspec, mF1, auc, pr_auc = eval_metric(all_preds, all_labels)
    
    log_str = f"  Eval Results: AUC={auc:.4f}, PR-AUC={pr_auc:.4f}, Acc={macc:.4f}, Loss={test_loss1.avg:.4f}"
    print_log(log_str, f_log)

    prediction_df = pd.DataFrame({
        "participant_id": all_ids,
        "label": all_labels,
        "prediction": all_preds
    })
    
    return auc, pr_auc, test_loss1.avg, prediction_df

def main():
    params = get_args()

    torch.manual_seed(params.seed)
    np.random.seed(params.seed)
    random.seed(params.seed)
    
    run_dir = os.path.join(params.log_dir, params.name, time.strftime("%Y%m%d-%H%M%S"))
    os.makedirs(run_dir, exist_ok=True)
    log_file = open(os.path.join(run_dir, 'log.txt'), 'a')
    with open(os.path.join(run_dir, 'params.json'), 'w') as f:
        json.dump(vars(params), f, indent=4)
    writer = SummaryWriter(os.path.join(run_dir, 'tensorboard'))

    print_log(f"Experiment Started: {params.name}", log_file)
    print_log(f"Results will be saved in: {run_dir}", log_file)

    # Data Loading 
    fold_manager = FoldManager(params)
    test_dataset, fold_datasets = fold_manager.get_folds()
    params.omic_input_dim = fold_manager.full_dataset.get_genomic_dim()
    test_loader = DataLoader(test_dataset, batch_size=params.batch_size, collate_fn=mil_collate_fn, shuffle=False)
    
    # Cross-Validation 
    results = {'val_auc': [], 'test_auc': [], 'val_prauc': [], 'test_prauc': []}
    all_val_preds, all_test_preds = [], []

    for fold in params.cv_folds:
        print_log(f"\n===== Processing Fold {fold+1}/{len(params.cv_folds)} =====", log_file)
        fold_run_dir = os.path.join(run_dir, f'fold_{fold+1}')
        os.makedirs(fold_run_dir, exist_ok=True)
        
        if params.model_type == 'TCR_only' or params.model_type == 'multimodel':
            model = TCRModel(params).to(params.device)
            trainable_params1 = list(model.classifier.parameters()) + list(model.attention.parameters()) + list(model.dimReduction.parameters())
            trainable_params2 = list(model.attCls.parameters())
            optimizer0 = torch.optim.Adam(trainable_params1, lr=params.lr, weight_decay=params.weight_decay)
            optimizer1 = torch.optim.Adam(trainable_params2, lr=params.lr, weight_decay=params.weight_decay)
            optimizers = (optimizer0, optimizer1)
        elif params.model_type == 'omic_only':
            model = SNN(params=params, omic_input_dim=params.omic_input_dim, model_size_omic='small', n_classes=params.num_cls).to(params.device)
            optimizer1 = torch.optim.Adam(model.parameters(), lr=params.lr, weight_decay=params.weight_decay)
            optimizers = (None, optimizer1)

        loss_fn = torch.nn.CrossEntropyLoss(reduction='none')
        train_dataset, val_dataset = fold_datasets[fold]
        train_loader = DataLoader(train_dataset, batch_size=params.batch_size, collate_fn=mil_collate_fn, shuffle=True, num_workers=params.num_workers)
        val_loader = DataLoader(val_dataset, batch_size=params.batch_size, collate_fn=mil_collate_fn, shuffle=False)

        best_val_auc, best_epoch, no_improve_count = 0, -1, 0
        
        for epoch in range(params.EPOCH):
            train_loss0, train_loss1 = train_epoch(model, train_loader, optimizers, loss_fn, params, epoch, log_file)
            val_auc, val_prauc, val_loss, val_preds = evaluate(model, val_loader, loss_fn, params, epoch, log_file)
            
            if val_auc > best_val_auc:
                best_val_auc, best_epoch, no_improve_count = val_auc, epoch, 0
                test_auc, test_prauc, _, test_preds = evaluate(model, test_loader, loss_fn, params, epoch, log_file)
                
                if params.isSaveModel:
                    torch.save({'model': model.state_dict()}, os.path.join(fold_run_dir, 'best_model.pth'))
                
                best_val_preds_fold = val_preds.assign(fold=fold+1)
                best_test_preds_fold = test_preds.assign(fold=fold+1)
                print_log(f"  * New Best Model @ Epoch {epoch+1}: Val AUC={val_auc:.4f}, Test AUC={test_auc:.4f}", log_file)
            else:
                no_improve_count += 1
            
            if params.early_stop and no_improve_count >= params.early_stop_patience:
                print_log(f"Early stopping at epoch {epoch+1}.", log_file)
                break
        
        results['val_auc'].append(best_val_auc)
        results['val_prauc'].append(val_prauc)
        if 'test_auc' in locals():
            results['test_auc'].append(test_auc)
            results['test_prauc'].append(test_prauc)
            all_val_preds.append(best_val_preds_fold)
            all_test_preds.append(best_test_preds_fold)

    results['val_auc'].append(np.mean(results['val_auc']))
    results['test_auc'].append(np.mean(results['test_auc']))
    results['val_prauc'].append(np.mean(results['val_prauc']))
    results['test_prauc'].append(np.mean(results['test_prauc']))
    
    metric_df = pd.DataFrame(results, index=[f'Fold {f+1}' for f in params.cv_folds] + ['Mean'])
    metric_df.to_csv(os.path.join(run_dir, 'AUC_metric.tsv'), sep='\t')
    print_log("\n===== Final CV Results =====", log_file)
    print_log(metric_df.to_string(), log_file)

    pd.concat(all_val_preds).to_csv(os.path.join(run_dir, 'validation_cv_prediciton.csv'), index=False)
    pd.concat(all_test_preds).to_csv(os.path.join(run_dir, 'test_cv_prediciton.csv'), index=False)
    
    log_file.close()


if __name__ == "__main__":
    main()