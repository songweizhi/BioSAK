import os
import glob
import argparse
from Bio import SeqIO


get_hit_seq_usage = '''
================================ get_hit_seq example commands ================================

BioSAK get_hit_seq -a assembly_dir -x fa -b blast_op -r RefSeq_16S.fasta -m 16S -o op.fa -f

==============================================================================================
'''


def sep_path_basename_ext(file_in):

    f_path, f_name = os.path.split(file_in)
    if f_path == '':
        f_path = '.'
    f_base, f_ext = os.path.splitext(f_name)
    f_ext = f_ext[1:]

    return f_name, f_path, f_base, f_ext


def get_hit_seq_seq(sample_id, marker, assembly_fa, ref_seq_file, blast_op, extracted_seq_file):

    assembly_seq_dict = dict()
    for each_seq in SeqIO.parse(assembly_fa, 'fasta'):
        assembly_seq_dict[each_seq.id] = str(each_seq.seq)

    seq_len_dict_28s = dict()
    for each_seq in SeqIO.parse(ref_seq_file, 'fasta'):
        seq_len_dict_28s[each_seq.id] = len(each_seq.seq)

    ctg_to_28s_dict = dict()
    for each_hit in open(blast_op):
        each_hit_split = each_hit.strip().split('\t')
        query_id = each_hit_split[0]
        subject_id = each_hit_split[1]
        query_len = seq_len_dict_28s[query_id]
        iden = float(each_hit_split[2])
        aln_len = int(each_hit_split[3])
        aln_cov = float("{0:.3f}".format(aln_len * 100 / query_len))
        sstart = int(each_hit_split[8])
        send = int(each_hit_split[9])
        if (iden >= 80) and (aln_cov >= 80):
            if subject_id not in ctg_to_28s_dict:
                ctg_to_28s_dict[subject_id] = set()
            ctg_to_28s_dict[subject_id].add('%s_%s' % (sorted([sstart, send])[0], sorted([sstart, send])[1]))

    extracted_seq_file_handle = open(extracted_seq_file, 'a')
    seq_index = 1
    for each_ctg in ctg_to_28s_dict:
        hit_list = sorted(list(ctg_to_28s_dict[each_ctg]))
        left_end_list = []
        right_end_list = []
        for seg in hit_list:
            seg_l = int(seg.split('_')[0])
            seg_r = int(seg.split('_')[1])
            left_end_list.append(seg_l)
            right_end_list.append(seg_r)

        if (max(left_end_list) - min(left_end_list) <= 50) and (max(right_end_list) - min(right_end_list) <= 50):
            ctg_seq = assembly_seq_dict[each_ctg]
            hit_seg_seq = ctg_seq[min(left_end_list):max(right_end_list)]
            extracted_seq_file_handle.write('>%s_%s_%s_%s\n' % (sample_id, marker, seq_index, each_ctg))
            extracted_seq_file_handle.write(hit_seg_seq + '\n')
            extracted_seq_file_handle.flush()
            seq_index += 1
        else:
            print('Skipped:\t%s\t%s\t%s' % (sample_id, each_ctg, '\t'.join(hit_list)))
    extracted_seq_file_handle.close()


def get_hit_seq(args):

    assembly_dir        = args['a']
    assembly_ext        = args['x']
    blast_op_dir        = args['b']
    ref_seq_file_16s    = args['r']
    op_fa               = args['o']
    marker_name         = args['m']
    force_overwrite     = args['f']

    if force_overwrite is True:
        if os.path.isfile(ref_seq_file_16s) is True:
            os.system('rm %s' % op_fa)
    else:
        if os.path.isfile(ref_seq_file_16s) is True:
            print('%s already exit, program exited!' % op_fa)
            exit()

    assembly_file_re    = '%s/*.%s' % (assembly_dir, assembly_ext)
    assembly_file_list  = glob.glob(assembly_file_re)

    for each_assembly in assembly_file_list:
        fa_name, fa_path, fa_base, fa_ext = sep_path_basename_ext(each_assembly)
        blast_op_txt = '%s/%s_%s.txt' % (blast_op_dir, fa_base, marker_name)
        get_hit_seq_seq(fa_base, marker_name, each_assembly, ref_seq_file_16s, blast_op_txt, op_fa)


if __name__ == '__main__':

    get_hit_seq_parser = argparse.ArgumentParser()
    get_hit_seq_parser.add_argument('-a',   required=True,                          help='assembly dir')
    get_hit_seq_parser.add_argument('-x',   required=True,                          help='assembly ext')
    get_hit_seq_parser.add_argument('-b',   required=True,                          help='blast_op_dir')
    get_hit_seq_parser.add_argument('-r',   required=True,                          help='reference sequence file')
    get_hit_seq_parser.add_argument('-m',   required=True,                          help='marker name, e.g., 16S, 18S, 28S, COI')
    get_hit_seq_parser.add_argument('-o',   required=True,                          help='output sequence file')
    get_hit_seq_parser.add_argument('-f',   required=False, action="store_true",    help='force overwrite')
    args = vars(get_hit_seq_parser.parse_args())
    get_hit_seq(args)
