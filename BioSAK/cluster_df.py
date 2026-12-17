import os
import argparse


cluster_df_usage = '''
======== cluster_df example command ========

BioSAK cluster_df -i matrix.txt -o op.pdf

============================================
'''


def cluster_df(args):

    file_in        = args['i']
    file_out       = args['o']

    pwd_self            = os.path.realpath(__file__)
    self_path           = '/'.join(pwd_self.split('/')[:-1])
    pwd_cluster_df_R    = '%s/cluster_df.R'   % self_path

    r_cmd = 'Rscript %s -i %s -o %s'    % (pwd_cluster_df_R, file_in, file_out)
    print(r_cmd)
    os.system(r_cmd)


if __name__ == '__main__':

    cluster_df_parser = argparse.ArgumentParser(usage=cluster_df_usage)
    cluster_df_parser.add_argument('-i',    required=True,  help='input data matrix file')
    cluster_df_parser.add_argument('-o',    required=True,  help='output pdf file')
    args = vars(cluster_df_parser.parse_args())
    cluster_df(args)
