import numpy as np
import pandas as p

def var_explained(data,model):
    
    ss_res = np.sum((data-model)**2)
    ss_tot = np.sum((data-np.mean(data))**2)
    
    return 1 - ss_res/ss_tot, ss_res, ss_tot

def var_explained_weighted_by_type(data,model,types,exceptions={'adaptive_other':1,'Diploid_adaptive':1},weighted=True):

    if weighted:
        counts,inv_counts = count_matrix(types,data,exceptions)

        ss_res = np.sum(((data-model)**2)/counts)
        ss_tot = np.sum(((data-np.mean(data))**2)/counts)

        return 1 - ss_res/ss_tot, ss_res, ss_tot
    else:
        return var_explained(data,model)

def calculate_fits(all_predictions,truth,best_rank_metric='mse'):

    fits = []

    for rank,predictions in all_predictions.items():

        if best_rank_metric == 'mse':
            fits.append(np.sum(np.square(predictions-truth)))
        elif best_rank_metric == 'variance_explained':
            fits.append(var_explained(truth,predictions)[0])
        else:
            raise Exception("Best rank metric provided is not valid") 
    
    return fits

def find_best_rank(all_predictions,truth,best_rank_metric='mse'):

    fits = calculate_fits(all_predictions,truth,best_rank_metric=best_rank_metric)

    if best_rank_metric == 'mse': # want the rank with lowest mean squared error
        best_rank = np.where(fits == min(fits))[0][0] + 1
    elif best_rank_metric == 'variance_explained': # want the rank with highest variance explained
        best_rank = np.where(fits == max(fits))[0][0] + 1  

    return  best_rank, fits


# def summarize_SVD_predictions(fitness_df,train_bcs,train_conditions,
#                     test_bcs='all_others',test_conditions='all_others',
#                     mutant_column='barcode',columns_to_exclude=[],):

    
    # summary_stats = 


    # mean_mutant_prediction = np.repeat(np.mean(B,axis=1),len(test_c)).reshape(len(test_m),len(test_c))

    # if mse:
    #     mean_fits = np.sum(np.square(D-mean_mutant_prediction))
    # elif likelihood:
    #     mean_fits = log_likelihood(mean_mutant_prediction,D,D_error)
    # elif weighted:
    #     mean_fits = var_explained_weighted_by_type(D,mean_mutant_prediction,types)[0]
    # else:
    #     mean_fits = var_explained(D,mean_mutant_prediction)[0]

    # mean_fits_by_condition = []

    # if by_condition:
    #     for k in range(len(test_c)):
    #         if mse:
    #             mean_fits_by_condition.append(np.sum(np.square(D[:,k]-mean_mutant_prediction[:,k])))
    #         elif weighted:
    #             mean_fits_by_condition.append(var_explained(D[:,k],mean_mutant_prediction[:,k],types)[0])
    #         else:
    #             mean_fits_by_condition.append(var_explained(D[:,k],mean_mutant_prediction[:,k])[0])
    
 
class svd_prediction_output:
    def __init__(self, name, best_prediction,  best_rank , all_predictions, truth, train_bcs,test_bcs,train_conditions,test_conditions, fits, train_mutant_locs,train_condition_locs,singular_values):
        
        self.name = name
        self.best_prediction = best_prediction
        self.best_rank = best_rank
        self.all_predictions = all_predictions
        self.true_fitnesses = truth
        self.train_bcs = train_bcs
        self.test_bcs = test_bcs
        self.train_conditions = train_conditions
        self.test_conditions = test_conditions
        self.fits = fits
        self.train_mutant_locs = train_mutant_locs
        self.train_condition_locs = train_condition_locs
        self.singular_values = singular_values


def SVD_predictions(fitness_df,train_bcs,train_conditions,name=None,
                    test_bcs='all_others',test_conditions='all_others',
                    mutant_column='barcode',columns_to_exclude=['genotype'],
                    best_rank=None,best_rank_metric = 'mse'):

    """ 
    Bi-cross validation using multiple folds of data matrix. 

    Method from Owen and Perry 2009.

    For each fold, we have the following data matrix:

                        "new conditions"  "old conditions"
    "new mutants"              A                  B
    "old mutants"              C                  D

    We first perform SVD on the D sub-matrix (using only training mutants and training conditions).
    For every pseudo inverse rank k approximation of D (denoted by D_k^+), we matrix multiply B * D_k^+ * C which gives the best estimate for A from the D_k approximation.

    We then evaluate prediction ability use the residual (eqn 3.3 from Owen and Perry 2009):

        A - B * D_k^+ * C 

    """
    if test_bcs != 'all_others':
        assert type(test_bcs) == list
    else:
        test_bcs = sorted([bc for bc in fitness_df['barcode'] if bc not in train_bcs])
        
    if test_conditions != 'all_others':
        assert type(test_conditions) == list
    else:
        test_conditions = sorted([col for col in fitness_df.columns 
                                  if col not in train_conditions + [mutant_column] + columns_to_exclude])
    
    # get indices of training and testing conditions
    used_conditions = train_conditions + test_conditions
    train_condition_ix = np.where(np.isin(used_conditions,train_conditions))[0]
    test_condition_ix = np.where(np.isin(used_conditions,test_conditions))[0]
    all_condition_ix = sorted(list(train_condition_ix)+list(test_condition_ix))
    
    # get indices of training and testing mutants
    used_mutants = [bc for bc in fitness_df['barcode'].values if bc in (list(train_bcs) + list(test_bcs))]
    train_mutant_ix = np.where(np.isin(used_mutants,train_bcs))[0]
    test_mutant_ix = np.where(np.isin(used_mutants,test_bcs))[0]
    all_mut_ix = sorted(list(np.where(np.isin(fitness_df['barcode'].values,used_mutants))[0]))
    
    # subset and re-order fitness matrix 
    fitness = fitness_df[used_conditions].values
    this_fitness = fitness[all_mut_ix,:][:,all_condition_ix]
    
    assert len(train_bcs) + len(test_bcs) == this_fitness.shape[0]
    assert len(train_conditions) + len(test_conditions) == this_fitness.shape[1]
    
    max_rank = min([len(train_conditions),len(train_bcs)])
    
    # divide the matrix into the component sub-matrices used for SVD
    A = this_fitness[np.repeat(test_mutant_ix,len(test_condition_ix)),np.tile(test_condition_ix,len(test_mutant_ix))].reshape(len(test_mutant_ix),len(test_condition_ix))
    B = this_fitness[np.repeat(test_mutant_ix,len(train_condition_ix)),np.tile(train_condition_ix,len(test_mutant_ix))].reshape(len(test_mutant_ix),len(train_condition_ix))
    C = this_fitness[np.repeat(train_mutant_ix,len(test_condition_ix)),np.tile(test_condition_ix,len(train_mutant_ix))].reshape(len(train_mutant_ix),len(test_condition_ix))
    D = this_fitness[np.repeat(train_mutant_ix,len(train_condition_ix)),np.tile(train_condition_ix,len(train_mutant_ix))].reshape(len(train_mutant_ix),len(train_condition_ix))

    # perform SVD on sub-matrix D (this is the submatrix with training conditions and training mutants)
    U2, s2, V2 = np.linalg.svd(D)

    # iterate through each rank and construct the best prediction associated with that rank
    all_predictions = {}
    prediction_dfs = {}
    for rank in range(1,max_rank+1):

        new_s = np.asarray(list(s2[:rank]) + list(np.zeros(s2[rank:].shape)))
        S2 = np.zeros((U2.shape[0],V2.shape[0]))
        S2[:min([U2.shape[0],V2.shape[0]]),:min([U2.shape[0],V2.shape[0]])] = np.diag(new_s)

        D_hat = np.dot(U2[:,:rank],np.dot(S2,V2)[:rank,:])
        A_hat = np.dot(B,np.dot(np.linalg.pinv(D_hat),C)) # Eqn 3.2 from Owen and Perry 2009

        all_predictions[rank] = A_hat

        A_hat_df = p.DataFrame(A_hat,columns=test_conditions)
        A_hat_df['barcode'] = test_bcs
        prediction_dfs[rank] = A_hat_df

    if not best_rank:
        best_rank,fits = find_best_rank(all_predictions,A,best_rank_metric=best_rank_metric)
    else:
        fits = calculate_fits(all_predictions,A,best_rank_metric=best_rank_metric)

    best_prediction = prediction_dfs[best_rank]

    truth_df = p.DataFrame(A,columns=test_conditions)
    truth_df['barcode'] = test_bcs

    svd_prediction_out = svd_prediction_output(name, best_prediction,  best_rank , prediction_dfs, truth_df, 
        train_bcs,test_bcs,train_conditions,test_conditions, fits, U2, V2, s2)

    return svd_prediction_out

    
def predictions_across_folds(fitness_df,condition_training_sets,n_mutant_folds=100,n_train_muts=100,seed=None,seed_list=None):

    if seed:
        np.random.seed(seed)

    # generate a list of seeds for each mutant list if a list of seeds is not passed in
    if not seed_list:
        seed_list = np.random.choice(range(1000000),n_mutant_folds) # get a list of seeds for the various mutant folds
    else:
        assert len(seed_list) == len(n_mutant_folds)
    
    # for each fold let's choose a new seed to use for that fold 
    # we keep this seed for every condition so we compare predictive power for the same mutant sets

    genotypes = {bc:genotype for bc,genotype in zip(fitness_df['barcode'].values,fitness_df['genotype'].values)}

    svd_out = {}
    svd_components = {}

    big_prediction_df = p.DataFrame(columns=['barcode','genotype','condition','true_fitness','predicted_fitness',
        # 'prediction_error',
        'n_components','training_name','condition_training_set','train_conditions','bc_training_set','train_bcs','mutant_seed'])

    for set_name,train_conditions in condition_training_sets.items():

        for fold in range(n_mutant_folds):
            
            np.random.seed(seed_list[fold]) # keep mutant seeds same for each fold across conditions

            # randomly choosing training mutants
            train_bcs = sorted(np.random.choice(fitness_df['barcode'].values,n_train_muts,replace=False))

            this_out = SVD_predictions(fitness_df,train_bcs,train_conditions,name=f'{set_name}_{fold}_{seed_list[fold]}')

            this_fold_df = p.DataFrame({'barcode':[bc for condition in this_out.test_conditions for bc in this_out.best_prediction['barcode'].values],
                            'genotype':[genotypes[bc] for condition in this_out.test_conditions for bc in this_out.best_prediction['barcode'].values],
                            'condition':[condition for condition in this_out.test_conditions for bc in this_out.best_prediction['barcode'].values],
                            'predicted_fitness':[this_out.best_prediction[condition].values[b] for condition in this_out.test_conditions for b,bc in enumerate(this_out.best_prediction['barcode'].values) ], 
                            'true_fitness':[this_out.true_fitnesses[condition].values[b] for condition in this_out.test_conditions for b,bc in enumerate(this_out.best_prediction['barcode'].values) ],
                            # 'prediction_error':[this_out.best_prediction[condition].values[b]-this_out.true_fitnesses[condition].values[b] for condition in this_out.test_conditions for b,bc in enumerate(this_out.best_prediction['barcode'].values) ], 
                            'n_components':this_out.best_rank,
                            'training_name':f'{set_name}_{fold}_{seed_list[fold]}' ,
                            'condition_training_set':set_name,
                            'train_conditions':';'.join(this_out.train_conditions),
                            'bc_training_set':fold,
                            'train_bcs':';'.join([str(barcode) for barcode in this_out.train_bcs]),
                            'mutant_seed':seed_list[fold]
                            },
                            )

            big_prediction_df = p.concat([big_prediction_df,this_fold_df])
        
    return big_prediction_df





