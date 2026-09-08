import torch
import torch.nn as nn
import numpy as np
import random

from Model.network import Classifier_1fc, DimReduction
from Model.Attention import Attention_Gated, Attention_with_Classifier
from Model.resnet import ResNet


class TCRModel(nn.Module):
    """
    A two-tiered MIL model for TCR sequence analysis, integrating with rna data modalities.
    
    The first tier processes TCR instance features, applies attention, and makes a group-level prediction.
    The second tier aggregates key instances identified in the first tier for a final bag-level prediction.
    """
    def __init__(self, params: argparse.Namespace):
        super().__init__()
        self.params = params
        self.device = params.device
        self.mDim = params.mDim
        self.num_cls = params.num_cls

        # First-Tier
        self.dimReduction = DimReduction(params.in_chn, self.mDim, params.numLayer_Res)
        self.attention = Attention_Gated(self.mDim)
        self.classifier = Classifier_1fc(self.mDim, self.num_cls, params.droprate)
        
        # Second-Tier
        self.attCls = self._get_bag_level_classifier(params)
        
        self.to(self.device)

    def _get_bag_level_classifier(self, params: argparse.Namespace) -> nn.Module:
        """Initializes the bag-level classifier based on model type."""
        model_type = params.model_type
        
        if model_type == 'TCR_only':
            return Attention_with_Classifier(L=self.mDim, num_cls=self.num_cls, droprate=params.droprate_2)
        
        elif model_type == 'multimodal':
            if params.rna_model == 'SNN':
                return TCR_and_RNA_Multimodal(
                    omic_input_dim=params.omic_input_dim,
                    droprate=params.droprate_2,
                    fusion_type=params.fusion
                )
            elif params.rna_model == 'resnet':
                pass


    def forward_subgroup(self, subFeat: torch.Tensor) -> tuple:
        """
        Forward pass for a subgroup of instances within a bag.

        Args:
            subFeat (torch.Tensor): A tensor of instance features for the subgroup.

        Returns:
            tuple: Contains group prediction, intermediate features, attended features, and aggregated feature tensor.
        """
        tmidFeat = self.dimReduction(subFeat)
        tAA = self.attention(tmidFeat).squeeze(0)
        tattFeats = torch.einsum('ns,n->ns', tmidFeat, tAA)
        tattFeat_tensor = torch.sum(tattFeats, dim=0, keepdim=True)
        tPredict = self.classifier(tattFeat_tensor)
        
        return tPredict, tmidFeat, tattFeats, tattFeat_tensor

    def get_cam(self, features: torch.Tensor) -> torch.Tensor:
        """
        Computes the Class Activation Map (CAM) for interpretability.

        Args:
            features (torch.Tensor): The feature tensor (batch, group, features).

        Returns:
            torch.Tensor: The transposed CAM maps.
        """
        # The weight for the last layer of the classifier
        tweight = list(self.classifier.parameters())[-2]
        # Calculate CAM: (batch, group, features) x (classes, features) -> (batch, classes, group)
        cam_maps = torch.einsum('bgf,cf->bcg', [features, tweight]).squeeze(0)
        return cam_maps.transpose(0, 1)

    def select_instances(self, cam_logits: torch.Tensor, instance_per_group: int, distill_type: str = "MaxS") -> torch.Tensor:
        """
        Selects key instances based on their CAM-derived prediction scores.

        Args:
            cam_logits (torch.Tensor): Logits for each instance (N_instances, N_classes).
            instance_per_group (int): The number of instances to select.
            distill_type (str): The selection strategy ('MaxS', 'MaxMinS', 'AFS').

        Returns:
            torch.Tensor or None: A tensor of selected indices, or None for 'AFS'.
        """
        softmax_scores = torch.softmax(cam_logits, dim=1)
        _, sorted_idx = torch.sort(softmax_scores[:, -1], descending=True)
        
        if distill_type == "MaxS":
            return sorted_idx[:instance_per_group].flatten()
        elif distill_type == "MaxMinS":
            top_idx = sorted_idx[:instance_per_group].flatten()
            min_idx = sorted_idx[-instance_per_group:].flatten()
            return torch.cat((top_idx, min_idx), dim=0)
        elif distill_type == "AFS":
            return None  # 'AFS' uses the aggregated feature, so no indices are returned
        else:
            raise ValueError(f"Unknown distillation type: {distill_type}")

class BilinearFusion(nn.Module):
    """
    A gated bilinear fusion module for combining two feature vectors.
    """
    def __init__(self, dim1=128, dim2=128, scale_dim1=1, scale_dim2=1, 
                 mmhid=256, dropout_rate=0.25, skip=True, gate1=True, gate2=True):
        super().__init__()
        
        self.skip = skip
        self.flags = {'gate1': gate1, 'gate2': gate2}
        
        # Dimensions calculation
        s_dim1 = dim1 // scale_dim1
        s_dim2 = dim2 // scale_dim2
        skip_dim = dim1 + dim2 if skip else 0

        # Sub-modules for Path 1
        self.path1 = nn.ModuleDict({
            'h': nn.Sequential(nn.Linear(dim1, s_dim1), nn.ReLU()),
            'z': nn.Bilinear(dim1, dim2, s_dim1),
            'o': nn.Sequential(nn.Linear(s_dim1, s_dim1), nn.ReLU(), nn.Dropout(dropout_rate))
        })

        # Sub-modules for Path 2
        self.path2 = nn.ModuleDict({
            'h': nn.Sequential(nn.Linear(dim2, s_dim2), nn.ReLU()),
            'z': nn.Bilinear(dim1, dim2, s_dim2),
            'o': nn.Sequential(nn.Linear(s_dim2, s_dim2), nn.ReLU(), nn.Dropout(dropout_rate))
        })

        # Post-fusion pipeline
        fusion_dim = (s_dim1 + 1) * (s_dim2 + 1)
        self.post_fusion = nn.Sequential(
            nn.Dropout(p=dropout_rate),
            nn.Linear(fusion_dim, 256),
            nn.ReLU()
        )
        
        self.output_layer = nn.Sequential(
            nn.Linear(256 + skip_dim, mmhid),
            nn.ReLU()
        )

    def _process_path(self, vec_main, vec_other, path_modules, use_gate):
        h = path_modules['h'](vec_main)
        if use_gate:
            z = path_modules['z'](vec_main, vec_other)
            return path_modules['o'](torch.sigmoid(z) * h)
        return path_modules['o'](h)

    def forward(self, vec1: torch.Tensor, vec2: torch.Tensor) -> torch.Tensor:
        # Process individual paths
        o1 = self._process_path(vec1, vec2, self.path1, self.flags['gate1'])
        o2 = self._process_path(vec2, vec1, self.path2, self.flags['gate2'])
            
        # Outer product-based fusion
        o1_ext = torch.cat([o1, torch.ones(o1.shape[0], 1, device=o1.device)], dim=1)
        o2_ext = torch.cat([o2, torch.ones(o2.shape[0], 1, device=o2.device)], dim=1)
        
        # Batch matrix multiplication
        o12 = torch.bmm(o1_ext.unsqueeze(2), o2_ext.unsqueeze(1)).flatten(start_dim=1)
        
        out = self.post_fusion(o12)
        
        if self.skip:
            out = torch.cat([out, vec1, vec2], dim=1)
        
        return self.output_layer(out)

def SNN_Block(dim1: int, dim2: int, dropout: float = 0.25) -> nn.Sequential:
    """A self-normalizing neural network block."""
    return nn.Sequential(
        nn.Linear(dim1, dim2),
        nn.ELU(),
        nn.AlphaDropout(p=dropout, inplace=False)
    )

class TCR_and_RNA_Multimodal(nn.Module):
    """
    Multimodal model fusing TCR-derived features and omics data using SNN and specified fusion.
    """
    def __init__(self, omic_input_dim: int, L: int = 512, D: int = 128, K: int = 1, droprate: float = 0.25, fusion_type: str = 'bilinear'):
        super().__init__()
        self.fusion_type = fusion_type
        self.attention_tcr = Attention_Gated(L=L, D=D, K=K)
        
        # Omics processing branch
        omic_hidden_dims = [256, 256, 256] 
        fc_omic = [SNN_Block(dim1=omic_input_dim, dim2=omic_hidden_dims[0])]
        for i in range(len(omic_hidden_dims) - 1):
            fc_omic.append(SNN_Block(dim1=omic_hidden_dims[i], dim2=omic_hidden_dims[i+1]))
        self.fc_omic = nn.Sequential(*fc_omic)

        # Fusion module
        tcr_feature_dim = L
        omic_feature_dim = omic_hidden_dims[-1]
        
        if self.fusion_type == 'concat':
            self.mm = nn.Sequential(
                nn.Linear(tcr_feature_dim + omic_feature_dim, 256), nn.ReLU(),
                nn.Linear(256, 256), nn.ReLU()
            )
            final_classifier_dim = 256
        elif self.fusion_type == 'bilinear':
            self.mm = BilinearFusion(dim1=tcr_feature_dim, dim2=omic_feature_dim, mmhid=256)
            final_classifier_dim = 256
        else:
            raise ValueError(f"Unsupported fusion type: {self.fusion_type}")

        self.classifier = Classifier_1fc(final_classifier_dim, num_cls=2, droprate=droprate)

    def forward(self, tcr_features: torch.Tensor, omic_features: torch.Tensor) -> torch.Tensor:
        # Process TCR features
        tcr_A = self.attention_tcr(tcr_features)  # K x N
        tcr_att_feat = torch.mm(tcr_A, tcr_features) # K x L (for K=1, it's 1 x L)
        
        # Process omics features
        omic_proc_feat = self.fc_omic(omic_features) # 1 x omic_feature_dim
        
        # Fuse features
        if self.fusion_type == 'concat':
            fused_feat = self.mm(torch.cat([tcr_att_feat, omic_proc_feat], dim=1))
        elif self.fusion_type == 'bilinear':
            fused_feat = self.mm(tcr_att_feat, omic_proc_feat)
        
        prediction = self.classifier(fused_feat)
        return prediction

# Sub-models
class RNA_SubModel(nn.Module):
    def __init__(self, main_model):
        super().__init__()
        self.main_model = main_model

    def forward(self, omics, x):
        return self.main_model(x.squeeze(0), omics)

class TCR_SubModel(nn.Module):
    def __init__(self, main_model):
        super().__init__()
        self.main_model = main_model

    def forward(self, x, omics):
        return self.main_model(x.squeeze(0), omics)