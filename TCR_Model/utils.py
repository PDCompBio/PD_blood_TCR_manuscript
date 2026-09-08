import torch
import numpy as np
from sklearn.metrics import roc_auc_score, roc_curve, precision_recall_curve, auc

def get_cam_1d(classifier, features):
    tweight = list(classifier.parameters())[-2]
    cam_maps = torch.einsum('bgf,cf->bcg', [features, tweight])
    return cam_maps

def optimal_thresh(fpr, tpr, thresholds):
    # Youden's J statistic
    j_scores = tpr - fpr
    idx = np.argmax(j_scores)
    return fpr[idx], tpr[idx], thresholds[idx]

def roc_threshold(label, prediction):
    label_np = label.cpu().numpy() if torch.is_tensor(label) else label
    pred_np = prediction.detach().cpu().numpy() if torch.is_tensor(prediction) else prediction
    
    fpr, tpr, thresholds = roc_curve(label_np, pred_np, pos_label=1)
    c_auc = roc_auc_score(label_np, pred_np)
    _, _, threshold_optimal = optimal_thresh(fpr, tpr, thresholds)
    
    return c_auc, threshold_optimal

def eval_metric(oprob, label):
    if torch.is_tensor(label):
        label_np = label.cpu().numpy()
    else:
        label_np = label
        label = torch.from_numpy(label)

    if torch.is_tensor(oprob):
        oprob_np = oprob.detach().cpu().numpy()
    else:
        oprob_np = oprob
        oprob = torch.from_numpy(oprob)

    precisions, recalls, thresholds = precision_recall_curve(label_np, oprob_np)

    f1_scores = 2 * (precisions[:-1] * recalls[:-1]) / (precisions[:-1] + recalls[:-1] + 1e-12)
    
    best_idx = np.argmax(f1_scores)
    max_F1 = f1_scores[best_idx]
    best_threshold = thresholds[best_idx]

    pr_auc = auc(recalls, precisions)

    preds = (oprob > best_threshold).float()
    targets = label.float()

    tp = ((preds == 1) & (targets == 1)).sum().float()
    tn = ((preds == 0) & (targets == 0)).sum().float()
    fp = ((preds == 1) & (targets == 0)).sum().float()
    fn = ((preds == 0) & (targets == 1)).sum().float()

    eps = 1e-12
    accuracy = (tp + tn) / (tp + tn + fp + fn + eps)
    precision_metric = tp / (tp + fp + eps)
    recall_metric = tp / (tp + fn + eps)
    specificity = tn / (tn + fp + eps)

    roc_auc = roc_auc_score(label_np, oprob_np)
    
    return (
        accuracy.item(), 
        precision_metric.item(), 
        recall_metric.item(), 
        specificity.item(), 
        max_F1.item(), 
        roc_auc, 
        pr_auc
    )