# Obtain the affinity corresponding to each protein
import os
import pandas as pd
import argparse


def main():
    parser = argparse.ArgumentParser()
    # parser.add_argument('--base_dir', required=False, default=os.getcwd(), help='Path to DEAttentionDTA directory')
    parser.add_argument('--index_file', required=True, help='Path to indexing file')
    # parser.add_argument('--data_dir', required=True, help='Path to directory containing data in pdbbind directory structure')
    parser.add_argument('--out_csv', required=True, help='Desired path of output affinity csv')
    args = parser.parse_args()
    
    with open(args.index_file,'r') as file:
        file = file.readlines()
        name = []
        affinity = []
    # The first six lines are not valid messages
        for i in range(6,len(file)):
            _content = file[i].split('  ')
            name.append(str(_content[0]))
            affinity.append(_content[3])
        data = {'PDBname':name,'affinity':affinity}
        frame = pd.DataFrame(data)
        frame.to_csv(args.out_csv, index=False)

if __name__ == '__main__':
    main()