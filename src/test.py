from torch.utils.data import DataLoader
import torch
import numpy as np
from torch import nn,optim
from bestmodel import MyModule
from Dataset import MyDataset
import sklearn.metrics as m
from numba import njit
import pandas as pd
import os
import warnings
warnings.filterwarnings('ignore')
import argparse
import time

def RMSE(y_true, y_pred):
    return np.sqrt(m.mean_squared_error(y_true, y_pred))
def MAE(y_true, y_pred):
    return m.mean_absolute_error(y_true, y_pred)
def MSE(y_true, y_pred):
    return m.mean_squared_error(y_true, y_pred)
from scipy.stats import pearsonr
def CORR(y_true, y_pred):
    return pearsonr(y_true, y_pred)[0]

from sklearn.linear_model import LinearRegression
def SD(y_true, y_pred):
    lr = LinearRegression().fit(np.array(y_pred).reshape(-1, 1), y_true)
    y_ = lr.predict(np.array(y_pred).reshape(-1, 1))
    return np.sqrt(np.square(y_true - y_).sum() / (len(y_pred) - 1))



@njit
def c_index(y_true, y_pred):
    summ = 0
    pair = 0

    for i in range(1, len(y_true)):
        for j in range(0, i):
            pair += 1
            if y_true[i] > y_true[j]:
                summ += 1 * (y_pred[i] > y_pred[j]) + 0.5 * (y_pred[i] == y_pred[j])
            elif y_true[i] < y_true[j]:
                summ += 1 * (y_pred[i] < y_pred[j]) + 0.5 * (y_pred[i] == y_pred[j])
            else:
                pair -= 1

    if pair != 0:
        return summ / pair
    else:
        return 0

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--data_dir', required=True, help='Path to directory containing data in pdbbind directory structure')
    parser.add_argument('--out_csv', required=True, help='Desired path of output sequence data csv')
    parser.add_argument('--dataset_name', required=True, help='Name of dataset (e.g., core2016)')
    parser.add_argument('--model_dir', default=f'/src/model/', help='Path to pretrained model weights')
    parser.add_argument('--affinity_csv', required=True, help='Path to affinity csv generated with affinity_pre_code.py')
    parser.add_argument('--seq_csv', required=True, help='Path to affinity csv generated with affinity_pre_code.py')
    args = parser.parse_args()
    
    device = "cuda:0" if torch.cuda.is_available() else "cpu"


    batch_size = 1
    max_seq_len = 1024
    max_smi_len = 256

    test_dataset = MyDataset(args.dataset_name, args.data_dir, max_seq_len, max_smi_len, args.affinity_csv, args.seq_csv)
    test_dataloader = DataLoader(test_dataset, batch_size=batch_size, shuffle=False)

    model = MyModule().to(device)

    ## Model fusion testing module
    fold_preds = {}  # fold index -> list of per-complex predictions
    target = []
    id = []
    t_inf = []  # accumulated inference time per complex across all folds
    for i in range(10):
        model.load_state_dict(torch.load(os.path.join(args.model_dir, f'Fold {i+1} best_model.ckpt')))
        model.eval()
        pre = []
        fold_times = []

        for id_name, smi_encode, seq_encode, pocket_encode, affinity in test_dataloader:
            t0 = time.time()
            with torch.no_grad():
                final_output = model(seq_encode, smi_encode, pocket_encode)
            fold_times.append(time.time() - t0)
            pre.extend(final_output.cpu().numpy().reshape(-1))
            if i == 0:
                id.extend(id_name)
                target.extend(affinity.cpu().numpy().reshape(-1))
        fold_preds[i] = pre
        if i == 0:
            t_inf = fold_times
        else:
            t_inf = [a + b for a, b in zip(t_inf, fold_times)]

    final_pre = np.mean([fold_preds[i] for i in range(10)], axis=0).tolist()

    # rmse = RMSE(final_pre, target)
    # mae = MAE(final_pre, target)
    # sd = SD(final_pre, target)
    # r = CORR(final_pre, target)
    # cl = c_index(final_pre, target)
    # print(f"total RMSE:{rmse}total MAE:{mae}total SD:{sd}total R:{r}total CL:{cl}")
    df = pd.DataFrame({"PDBname": id, **{f"fold{i+1}_pred": fold_preds[i] for i in range(10)}, "pK_predicted": final_pre, "t_inf_s": t_inf})
    df.to_csv(args.out_csv, index=False)

    ## Multi model testing module
    for i in range(10):

        model.load_state_dict(torch.load(os.path.join(args.model_dir, f'Fold {i+1} best_model.ckpt')))
        model.eval()
        pre = []
        target = []

        for id_name, smi_encode, seq_encode, pocket_encode, affinity in test_dataloader:
            with torch.no_grad():
                final_output = model(seq_encode, smi_encode, pocket_encode)
            pre.extend(final_output.cpu().numpy().reshape(-1))
            target.extend(affinity.cpu().numpy().reshape(-1))

        # rmse = RMSE(final_pre, target)
        # mae = MAE(final_pre, target)
        # sd = SD(final_pre, target)
        # r = CORR(final_pre, target)
        # cl = c_index(final_pre, target)
        # print(f"Fold {i+1} RMSE:" + str(rmse)+"MAE:" + str(mae)+"SD:" + str(sd) + "R:"+ str(r) + "CL:" + str(cl))


if __name__ == '__main__':
    main()