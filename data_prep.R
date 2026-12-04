# =============================================================================
# MA685 Project 2 - data_prep.R
# Shared data cleaning for every main script, so Q1, Q2 and Q3 use the
# same patients. This is the ONLY file that reads cirrhosis.csv.
#
# Use:  source('data_prep.R')
#
# Creates:
#   clean    - the 276 complete-case trial patients (rows 1-312 of the csv), 14 columns
#   y_stage  - factor, Ludwig stage 1-4              (Q1 class label)
#   y_cirr   - factor, '4' vs. '1-3'                 (Q2 binary label for the NN)
#   X        - model matrix of all 13 predictors, dummies for Sex/Spiders/Edema/
#              Hepatomegaly (same as Project 1 XSet3)
#   X_num    - the 9 numerical predictors only (clustering / visualization option)
#
# Cleaning is copied from Project 1 (multi_nom_main.R) so results stay comparable.
# Stage counts after cleaning: 12 / 59 / 111 / 94.
# =============================================================================

mydata = read.csv('cirrhosis.csv')

#DATA CLEANING
# rows 1-312 are the randomized trial patients; 313-418 are missing most lab values
cols = c("Age","Sex","Spiders","Edema","Bilirubin","Albumin","Alk_Phos","SGOT",
         "Platelets","Cholesterol","Tryglicerides","Hepatomegaly","Copper","Stage")
clean = mydata[1:312, cols]
clean = clean[complete.cases(clean), ]
rownames(clean) = NULL

#LABELS
y_stage = factor(clean$Stage)
y_cirr  = factor(ifelse(clean$Stage == 4, '4', '1-3'), levels = c('1-3', '4'))

#PREDICTORS
X = model.matrix(~ Age + Sex + Spiders + Edema + Bilirubin + Albumin + Alk_Phos +
                   SGOT + Platelets + Cholesterol + Tryglicerides + Hepatomegaly + Copper,
                 data = clean)[, -1]

num_cols = c("Age","Bilirubin","Albumin","Alk_Phos","SGOT",
             "Platelets","Cholesterol","Tryglicerides","Copper")
X_num = as.matrix(clean[, num_cols])
