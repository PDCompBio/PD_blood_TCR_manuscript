import torch
import torch.nn as nn
import torch.nn.functional as F
from Model.model_utils import SNN_Block, init_max_weights

class SNN(nn.Module):
    def __init__(self, params, omic_input_dim: int, model_size_omic: str = 'small', n_classes: int = 2):
        super(SNN, self).__init__()
        
        self.n_classes = n_classes
        self.size_dict_omic = {
            'small': [256, 256],
            # Add more sizes here if needed: 'big': [512, 512, 256]
        }

        # Build feature extractor
        hidden_dims = self.size_dict_omic.get(model_size_omic, [256, 256])
        
        layers = []
        in_dim = omic_input_dim
        for i, out_dim in enumerate(hidden_dims):
            dropout = 0.25 if i > 0 else 0.0
            layers.append(SNN_Block(dim1=in_dim, dim2=out_dim, dropout=dropout))
            in_dim = out_dim
            
        self.fc_omic = nn.Sequential(*layers)
        self.classifier = nn.Linear(hidden_dims[-1], n_classes)

        init_max_weights(self)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        features = self.fc_omic(x)
        logits = self.classifier(features)
        return logits

    def relocate(self):
        """
        Handles data parallelism and moves the model to the appropriate device.
        """
        device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

        if torch.cuda.device_count() > 1:
            self.fc_omic = nn.DataParallel(self.fc_omic)
        
        self.to(device)