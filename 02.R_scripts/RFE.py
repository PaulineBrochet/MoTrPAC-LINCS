import pandas as pd
from sklearn.feature_selection import RFE
from sklearn.linear_model import LinearRegression
from sklearn.metrics import r2_score
from joblib import Parallel, delayed
from sklearn.model_selection import train_test_split
import os


# Define the path to your data
#path = '/Users/paulinebrochet/Desktop/MoTrPAC_LINCS/02.Results/02.Rat/02.Files_for_RFE/'
path = '/Users/paulinebrochet/Desktop/MoTrPAC_LINCS/02.Results/02.Rat/03.Files_for_RFE_per_sex/'

list_tissues = ['ADRNL', 'BAT', 'BLOOD', 'COLON', 'CORTEX', 'HEART', 'HIPPOC', 'HYPOTH', 'KIDNEY', 'LIVER', 'LUNG', 'OVARY', 'SKMGN', 'SKMVL', 'SMLINT', 'SPLEEN', 'TESTES', 'VENACV', 'WATSC']

sex = 'male'

# Define the function to apply RFE, fit the model, and calculate R²
def apply_rfe(tissue, X, y, n_features):
    # Split the data into training and testing sets
    X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.2, random_state=42, stratify=y)
    
    # Initialize the model and RFE
    model = LinearRegression()
    selector = RFE(model, n_features_to_select=n_features)
    selector = selector.fit(X_train, y_train)  # Fit RFE on training data
    
    # Get the names of the selected features
    selected_features = X_train.columns[selector.support_].tolist()
    
    # Fit a new model using the selected features on the training data
    X_train_selected = X_train[selected_features]
    model.fit(X_train_selected, y_train)
    
    # Get R² score on the test data
    X_test_selected = X_test[selected_features]
    r2 = model.score(X_test_selected, y_test)
    
    # Return the selected features, the number of features, and the R² score
    return [(feature, n_features, r2) for feature in selected_features]

# Iterate over tissues
for tissue in list_tissues:
    file = path + tissue + '_' + sex + '.csv'
    if os.path.exists(file):

        data = pd.read_csv(file)
        # Separate the features and target (group label)
        X = data.drop(columns=["group"])  # Features
        y = data["group"]  # Target variable (timepoint group)

        # Run RFE in parallel for selecting 100 and 200 features
        result = Parallel(n_jobs=6)(delayed(apply_rfe)(tissue, X, y, n_features)
                                    for n_features in [50, 100, 200, 300, 400, 500, 600, 700, 800, 900, 1000])  # Only run for 100 and 200 features
                                    #for n_features in range(25, X.shape[1] + 1, 25))  # Adjust step as needed
        # Flatten the results
        selected_features_df = [item for sublist in result for item in sublist]

        # Convert the results into a DataFrame and save
        selected_features_df = pd.DataFrame(selected_features_df, columns=["Feature", "Num_Features", "R2_Score"])
        selected_features_df.to_csv(path + tissue + '_' + sex + '_RFE.csv', index=False)
