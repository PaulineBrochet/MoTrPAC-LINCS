import pandas as pd
from sklearn.feature_selection import RFE
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score
from joblib import Parallel, delayed
from sklearn.model_selection import train_test_split
import os

# Define the path to your data
path = '/Users/paulinebrochet/Desktop/MoTrPAC_LINCS/02.Results/02.Rat/02.Files_for_RFE/'
path_results = '/Users/paulinebrochet/Desktop/MoTrPAC_LINCS/02.Results/02.Rat/03.RFE_results/'

list_tissues = ['ADRNL', 'BAT', 'BLOOD', 'COLON', 'CORTEX', 'HEART', 'HIPPOC', 'HYPOTH', 'KIDNEY', 'LIVER', 'LUNG', 'OVARY', 'SKMGN', 'SKMVL', 'SMLINT', 'SPLEEN', 'TESTES', 'VENACV', 'WATSC']

sex = 'male'
test = 'training'

# Define the function to apply RFE, fit the logistic regression model, and calculate accuracy
def apply_rfe(tissue, X, y, n_features):
    # Split the data into training and testing sets
    X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.3, random_state=42, stratify=y)
    
    # Initialize the model and RFE
    model = LogisticRegression(max_iter=1000)  # Set max_iter to ensure convergence
    selector = RFE(model, n_features_to_select=n_features)
    selector = selector.fit(X_train, y_train)  # Fit RFE on training data
    
    # Get the names of the selected features
    selected_features = X_train.columns[selector.support_].tolist()
    
    # Fit a new model using the selected features on the training data
    X_train_selected = X_train[selected_features]
    model.fit(X_train_selected, y_train)
    
    # Get accuracy score on the test data
    X_test_selected = X_test[selected_features]
    y_pred = model.predict(X_test_selected)
    accuracy = accuracy_score(y_test, y_pred)
    
    # Return the selected features, the number of features, and the accuracy score
    return [(feature, n_features, accuracy) for feature in selected_features]

# Iterate over tissues
for tissue in list_tissues:
    file = path + tissue + '_' + test + '_' + sex + '.csv'
    if os.path.exists(file):

        data = pd.read_csv(file)
        # Separate the features and target (group label)
        X = data.drop(columns=["group"])  # Features
        y = data["group"]  # Target variable (binary group labels)

        # Run RFE in parallel for selecting different numbers of features
        result = Parallel(n_jobs=6)(delayed(apply_rfe)(tissue, X, y, n_features)
                                    for n_features in [20, 50, 100, 200, 300, 400, 500, 600, 700, 800, 900, 1000])  # Adjust n_features as needed
        
        # Flatten the results
        selected_features_df = [item for sublist in result for item in sublist]

        # Convert the results into a DataFrame and save
        selected_features_df = pd.DataFrame(selected_features_df, columns=["Feature", "Num_Features", "Accuracy"])
        selected_features_df.to_csv(path_results + tissue + '_' + test + '_' + sex + '_RFE_accuracy.csv', index=False)
