import os
import glob
import argparse
from Bio import SeqIO


def sep_path_basename_ext(file_in):

    f_path, f_name = os.path.split(file_in)
    if f_path == '':
        f_path = '.'
    f_base, f_ext = os.path.splitext(f_name)
    f_ext = f_ext[1:]

    return f_name, f_path, f_base, f_ext


########################################################################################################################

seq_file_in     = '/Users/songweizhi/Desktop/SMP/Sponge_marker_gene_from_Tom/raw'
file_extension  = 'fasta'

op_dir          = '/Users/songweizhi/Desktop/SMP/Sponge_marker_gene_from_Tom'

########################################################################################################################

seq_in_re = '%s/*.%s' % (seq_file_in, file_extension)
seq_in_list = glob.glob(seq_in_re)

for each_fa in seq_in_list:
    fa_name, fa_path, fa_base, fa_ext = sep_path_basename_ext(each_fa)
    op_fa = '%s/%s' % (op_dir, fa_name)
    op_fa_handle = open(op_fa, 'w')
    for each in SeqIO.parse(each_fa, 'fasta'):
        seq_id = each.id
        seq_str = str(each.seq).upper()
        op_fa_handle.write('>%s\n' % seq_id)
        op_fa_handle.write('%s\n' % seq_str)
    op_fa_handle.close()
