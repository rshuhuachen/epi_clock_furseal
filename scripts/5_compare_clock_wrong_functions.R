#### Comparing clock

source("scripts/functions/function_wrong_clock.R")
### in our function, we make sure to only use the partial dataset to tune hyperparameters, we use the same folds for alpha tuning, 
# and we impute only using the training data

# to understand the importance of these steps, we now compare the output to functions that do one of the three things wrong

### Wrong: hyperparameter tuning with the full dataset instead of training dataset

