import torch
import numpy as np
import torch.nn as nn
import torch.optim as optim
from sklearn.preprocessing import StandardScaler
import pandas as pd
from sklearn.metrics import r2_score
from sklearn.cross_decomposition import PLSRegression
from captum.attr import IntegratedGradients
###############################################################################
class DataPreparationModule:
    def __init__(self):
        """
        Initializes training module for prediction of plant traits based on HSR data.

        """
        self.scaler_X_nn           = StandardScaler()
        self.scaler_y_nn           = StandardScaler()
        self.scaler_X_plsr      = StandardScaler()
        self.scaler_y_plsr      = StandardScaler()
        
    def combine_species_data(self, file_names, sp_list, hsr_columns, trait_list):
        """
        Combines and processes hyperspectral data from multiple species.
        
        Args:
            sp_list (list): 
                List of species identifiers used to construct filenames for each species' dataset.
            
            file_names: 
                A list containing two strings: [measured_suffix, simulated_suffix]. These are used to build
                the complete filenames for each species, e.g., f"{species}_{suffix}.csv".
                
                Note:
                    - The full file name is generated as: "species_measured_suffix.csv" and "species_simulated_suffix.csv".
                    - Both measured and simulated files must have the same number of samples and corresponding row alignment,
                      as expected from the R-generated datasets.
                    
            hsr_columns: List of hyperspectral wavelength columns (400-2450nm)
            trait_list: List of plant traits to analyze
            
        Returns:
            tuple: (X_type1, X_type2, y_train, y_train)
                - X_type1: Simulated hyperspectral data array
                - X_type2: Measured hyperspectral data array
                - y_train: Target trait values (returned twice for consistency)
        """
       
        df_sim = pd.DataFrame()
        df_mes = pd.DataFrame()
        
        for sp_t in sp_list:       
            df_temp_mes = pd.read_csv(f'data/{sp_t}_{file_names[0]}.csv') 
            df_temp_sim = pd.read_csv(f'data/{sp_t}_{file_names[1]}.csv')
                
            df_mes = pd.concat([df_mes, df_temp_mes])
            df_mes = df_mes.dropna(subset=trait_list)
            
            df_sim = pd.concat([df_sim, df_temp_sim])
            df_sim = df_sim.dropna(subset=trait_list)
             
        X_type1 = df_sim[hsr_columns].values
        X_type2 = df_mes[hsr_columns].values
        y_train = df_sim[trait_list].values
        return X_type1, X_type2, y_train, y_train
    
    def scale_train_data(self, X_train, y_train, measure_type='nn'):
        """
        Standardizes training data using StandardScaler.
        
        Args:
            X_train: Raw input features array
            y_train: Raw target values array
            
        Returns:
            tuple: (X_train_scaled, y_train_scaled)
                - X_train_scaled: Standardized input features
                - y_train_scaled: Standardized target values
        """
        # check if used for neural newtork or plsr model
        if measure_type=='plsr':
            X_train_scaled = self.scaler_X_plsr.fit_transform(np.array(X_train)) 
            y_train_scaled = self.scaler_y_plsr.fit_transform(np.array(y_train)) 
        elif measure_type=='nn':
            X_train_scaled = self.scaler_X_nn.fit_transform(np.array(X_train)) 
            y_train_scaled = self.scaler_y_nn.fit_transform(np.array(y_train))
        return X_train_scaled, y_train_scaled
    
    def scale_test_data(self, X_test, y_test, measure_type='nn'):
        """
        Standardizes testing data using StandardScaler.
        
        Args:
            X_test: Raw input features array
            y_test: Raw target values array
            
        Returns:
            tuple: (X_train_scaled, y_train_scaled)
                - X_train_scaled: Standardized input features
                - y_train_scaled: Standardized target values
        """
        if measure_type=='plsr':
            X_test_scaled = self.scaler_X_plsr.transform(np.array(X_test))
            y_test_scaled = self.scaler_y_plsr.transform(np.array(y_test))
        elif measure_type=='nn':
            X_test_scaled = self.scaler_X_nn.transform(np.array(X_test))
            y_test_scaled = self.scaler_y_nn.transform(np.array(y_test))
        return X_test_scaled, y_test_scaled 
###############################################################################
###############################################################################
class MLPRegressor(nn.Module):
    def __init__(self, input_dim, hidden_dims, output_dim):
        """
        Neural Network architecture for regression tasks.
        Args:
            input_dim: Number of input features 
            hidden_dims: List of hidden layer dimensions 
            output_dim: Number of output dimensions 
        """
        super(MLPRegressor, self).__init__()
        layers = []
        layers.append(nn.Linear(input_dim, hidden_dims[0]))
        layers.append(nn.ReLU())
        
        for i in range(1, len(hidden_dims)):
            layers.append(nn.Linear(hidden_dims[i-1], hidden_dims[i]))
            layers.append(nn.ReLU())
            
        layers.append(nn.Linear(hidden_dims[-1], output_dim))
        self.network = nn.Sequential(*layers)
    
    def forward(self, x):
       """
       Forward pass of neural network.
       
       Args:
           x: Input tensor of hyperspectral data
           
       Returns:
           tensor: Predicted trait values
       """
       return self.network(x)

###############################################################################
class TrainingModule:
    def __init__(self):
        pass

    def train_NN_model(self, model, source_loader_scaled, trait_params):
        """
        Trains a neural network using Adam optimizer and learning rate scheduling.

        Args:
            model: PyTorch neural network model
            source_loader: DataLoader for training data
            trait_params (dict): Training parameters

        Returns:
            tuple: (trained model, loss_array)
        """
        device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')
        model.to(device)
        criterion = nn.MSELoss()
        optimizer = optim.Adam(
            model.parameters(),
            lr=trait_params['start_lr'],
            weight_decay=trait_params['weight_decay']
        )
        scheduler = optim.lr_scheduler.StepLR(
            optimizer,
            step_size=trait_params['step_size'],
            gamma=trait_params['gamma']
        )

        model.train()
        loss_ls = []

        for epoch in range(trait_params['epochs']):
            epoch_loss = [] 
            for batch_idx, (source_data, source_label) in enumerate(source_loader_scaled):
                source_data, source_label = source_data.to(device), source_label.to(device)
                optimizer.zero_grad()
                task_pred = model(source_data)
                task_loss = criterion(task_pred, source_label)
                task_loss.backward()
                optimizer.step()
                epoch_loss.append(task_loss.item())  
        
            loss_ls.append(np.mean(epoch_loss))
            scheduler.step()


        model.cpu()  
        return model, np.array(loss_ls)

    def train_PLSR_model(self, X_train, y_train, n_comp=30):
        """
        Trains a Partial Least Squares Regression (PLSR) model.

        Args:
            X_train (ndarray): Training feature data
            y_train (ndarray): Training target data
            n_comp (int): Number of PLSR components

        Returns:
            Trained PLSRegression model
        """
        plsr_model = PLSRegression(n_components=n_comp)
        plsr_model.fit(X_train, y_train)
        return plsr_model

###############################################################################
###############################################################################
class TestingModule:
    def __init__(self):
        pass        
    def evaluate_PLSR_model(self, plsr_model, X_test_scaled, y_test_scaled):
        """
        Evaluates Partial Least Squares Regression model.
        
        Args:
            model: Trained PLSR model
        Returns:
            tuple: (r_values, r2_scores)
                - r_values: List of correlation coefficients per trait
                - r2_scores: List of R² scores per trait
        """
        
        y_pred = plsr_model.predict(X_test_scaled)

        r2_scores = []
        r_values = []
        for i in range( y_test_scaled.shape[1]):
            r2 = r2_score(y_test_scaled[:, i], y_pred[:, i])
            r = np.corrcoef(y_test_scaled[:, i], y_pred[:, i])[0, 1]
            r2_scores.append(r2)
            r_values.append(r)
            
        return r_values, r2_scores
    
    def evaluate_NN_model(self, nn_model, X_test_scaled, y_test_scaled):
        """
        Evaluates neural network performance on test data.
        
        Args:
            model: Trained PyTorch model
            
            
        Returns:
            tuple: (r_values, r2_scores)
                - r_values: List of correlation coefficients per trait
                - r2_scores: List of R² scores per trait
        """
        nn_model.eval()
        with torch.no_grad():
            target_data = torch.tensor(X_test_scaled, dtype=torch.float32)
            target_label = torch.tensor(y_test_scaled, dtype=torch.float32)
            target_pred = nn_model(target_data) 
            
            r_values = []
            r2_scores = []
            for i in range(target_label.shape[1]):
                r = np.corrcoef(target_label.numpy()[:, i], target_pred.numpy()[:, i])[0, 1]
                r2 = r2_score(target_label.numpy()[:, i], target_pred.numpy()[:, i])
                r_values.append(r)
                r2_scores.append(r2)
                
        return r_values, r2_scores
    
    def compute_NN_IG(self, nn_model, X_data_numpy):
        """
        Computes Integrated Gradients for feature importance analysis.
        Args:
            nn_model: Trained neural network model
            X_numpy: Input train/test X data
            plot: Whether to plot feature importance
        Returns:
            Feature importance scores
        """
        X_tensor = torch.tensor(X_data_numpy, dtype=torch.float32, requires_grad=True)
        
        ig = IntegratedGradients(nn_model)
        attributions, delta = ig.attribute(X_tensor, target=0, return_convergence_delta=True)
        average_attributions = torch.mean(attributions, dim=0)
        average_attributions = average_attributions.detach().cpu().numpy()
               
        return average_attributions

