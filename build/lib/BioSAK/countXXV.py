import os
import argparse
import pandas as pd
import os
import glob
import argparse
import numpy as np
from Bio import SeqIO
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt

countXXV_usage = '''
============================ countXXV example commands ============================

BioSAK countXXV -f -i df.txt -o op_dir -id nodes.txt -cog_db arCOGdef.tab
BioSAK countXXV -f -i df.txt -o op_dir -id nodes.txt -desc ko00001.keg
BioSAK countXXV -f -i df.txt -o op_dir -id nodes.txt -desc CAZyDB.fam-activities

Count output table columns:
:x    Copy
:n    Copy
:p    Families
:m    Multi-copy families
:g    Gain
:l    Loss
++    Expansion
--    Contraction
:d    Change

===================================================================================
'''


def sep_path_basename_ext(file_in):

    f_path, f_name = os.path.split(file_in)
    if f_path == '':
        f_path = '.'
    f_base, f_ext = os.path.splitext(f_name)
    f_ext = f_ext[1:]

    return f_name, f_path, f_base, f_ext


def get_bar_plot(num_list_1, num_list_1_label, num_list_2, num_list_2_label, label_list, title_str, x_axis_label, output_plot):

    num_list_1 = num_list_1[::-1]
    num_list_2 = num_list_2[::-1]
    label_list = label_list[::-1]

    y = np.arange(len(label_list))  # The label locations
    height = 0.3  # The height of the bars
    fig, ax = plt.subplots(figsize=(8, (len(label_list)*0.3)))

    # Plot horizontal bars
    ax.barh(y - height / 2, num_list_1, color='#90EE90', height=height, label=num_list_1_label)
    ax.barh(y + height / 2, num_list_2, color='#F87C63', height=height, label=num_list_2_label)

    # Add text for labels and title
    ax.set_xlabel(x_axis_label)
    ax.set_title(title_str)

    # Configure the Y-axis ticks on the right side
    ax.set_yticks(y)
    ax.set_yticklabels(label_list)
    ax.yaxis.tick_right()
    ax.yaxis.set_label_position("right")

    # CRITICAL: Invert the X-axis to align bars to the right and put 0 on the right
    ax.invert_xaxis()

    ax.legend()
    fig.tight_layout()
    plt.savefig(output_plot)
    plt.close()


def dict_to_txt(dict_by_fun, col_id_list, col_id_list_with_desc, fun_desc_dict, min_num, df_txt):

    df_txt_handle = open(df_txt, 'w')
    df_txt_handle.write('\t%s\tDescription\n' % '\t'.join(col_id_list_with_desc))
    for fun in dict_by_fun:
        fun_desc = fun_desc_dict[fun]
        node_set = dict_by_fun[fun]
        if len(node_set) >= min_num:
            value_list = [fun]
            for each_interested_node in col_id_list:
                if each_interested_node in node_set:
                    value_list.append('1')
                else:
                    value_list.append('0')
            df_txt_handle.write('%s\t%s\n' % ('\t'.join(value_list), fun_desc))
    df_txt_handle.close()


def countXXV(args):

    count_op_df_txt                 = args['i']
    op_dir                          = args['o']
    nodes_txt                       = args['id']
    export_expansion_contraction    = args['ec']
    force_create_op_dir             = args['f']
    cog_db_dir                      = args['cog_db']
    kegg_db_dir                     = args['kegg']
    cazy_db_dir                     = args['cazy']

    # create output folder
    if os.path.isdir(op_dir) is True:
        if force_create_op_dir is True:
            os.system('rm -r %s' % op_dir)
        else:
            print('Output folder detected, program exited!')
            exit()
    os.system('mkdir %s' % op_dir)

    fun_desc_dict = dict()
    cog_cate_desc_dict = dict()
    if cog_db_dir is not None:
        fun_20_tab   = '%s/fun-20.tab'   % cog_db_dir
        arCOGdef_tab = '%s/arCOGdef.tab' % cog_db_dir

        for each_line in open(fun_20_tab):
            each_line_split = each_line.strip().split('\t')
            cog_cate_desc_dict[each_line_split[0]] = each_line_split[2]

        for each_line in open(arCOGdef_tab, encoding="ISO-8859-1"):
            each_line_split = each_line.strip().split('\t')
            fun_id = each_line_split[0]
            fun_cat = each_line_split[1]
            fun_desc = each_line_split[3]
            fun_desc_dict[fun_id] = '%s__%s' % (fun_cat, fun_desc)
    if kegg_db_dir is not None:
        pass
    if cazy_db_dir is not None:
        pass

    # # read in col_desc_txt
    # fun_desc_dict = dict()
    # if fun_desc_txt is not None:
    #     if os.path.isfile(fun_desc_txt) is False:
    #         print('%s not found, program exited!' % fun_desc_txt)
    #         exit()
    #     col_desc_txt_name, _, _, _ = sep_path_basename_ext(fun_desc_txt)
    #     if col_desc_txt_name == 'arCOGdef.tab':
    #         for each_line in open(fun_desc_txt, encoding="ISO-8859-1"):
    #             each_line_split = each_line.strip().split('\t')
    #             fun_id   = each_line_split[0]
    #             fun_cat  = each_line_split[1]
    #             fun_desc = each_line_split[3]
    #             fun_desc_dict[fun_id] = '%s__%s' % (fun_cat, fun_desc)
    #     elif col_desc_txt_name == 'ko00001.keg':
    #         for each_line in open(fun_desc_txt):
    #             if each_line[0] in ['A', 'B', 'C', 'D']:
    #                 each_line_split = each_line.strip().split(' ')
    #                 if each_line[0] == 'A':
    #                     current_A_id = each_line_split[0]
    #                     current_A_desc = ' '.join(each_line_split[1:])
    #                     fun_desc_dict[current_A_id] = current_A_desc
    #                 elif each_line[0] == 'B':
    #                     if len(each_line_split) > 1:
    #                         current_B_id = each_line_split[2]
    #                         current_B_desc = ' '.join(each_line_split[3:])
    #                         fun_desc_dict[current_B_id] = current_B_desc
    #                 elif each_line[0] == 'C':
    #                     current_C_id = each_line_split[4]
    #                     current_C_desc = ' '.join(each_line_split[5:])
    #                     fun_desc_dict[current_C_id] = current_C_desc
    #                 elif each_line[0] == 'D':
    #                     current_D_id = each_line_split[6]
    #                     current_D_desc = ' '.join(each_line_split[7:])
    #                     fun_desc_dict[current_D_id] = current_D_desc
    #     elif col_desc_txt_name == 'CAZyDB.fam-activities.txt':
    #         for each_fam in open(fun_desc_txt):
    #             each_fam_split = each_fam.strip().split('	  ')
    #             if len(each_fam_split) == 2:
    #                 fam_id = each_fam_split[0]
    #                 fam_activities = each_fam_split[1]
    #                 fam_activities = fam_activities.replace('\t', '_')
    #                 fam_activities = fam_activities.replace(' ', '_')
    #                 fam_activities = fam_activities.replace('_/_', '/')
    #                 fam_activities = fam_activities.replace(';_', ';')
    #                 fam_activities = fam_activities.replace('_(', '(')
    #                 fam_activities = fam_activities.replace(');;', ');')
    #                 fam_activities = fam_activities.replace('._', '.')
    #                 fam_activities = fam_activities.replace('EC_', 'EC')
    #                 fam_activities = fam_activities.replace(':_', ':')
    #                 fam_activities = fam_activities.replace(';_', ';')
    #                 fam_activities = fam_activities.replace(',_', ',')
    #                 fam_activities = fam_activities.replace(':', '_')
    #                 fam_activities = fam_activities.replace('_;', ';')
    #                 fam_activities = fam_activities.replace('_[', '[')
    #                 fam_activities = fam_activities.strip()
    #                 fun_desc_dict[fam_id] = fam_activities
    #                 fun_desc_dict[fam_id] = '%s__%s' % (fam_id, fam_activities)
    #     else:
    #         for each_line in open(fun_desc_txt):
    #             each_line_split = each_line.strip().split('\t')
    #             fun_desc_dict[each_line_split[0]] = each_line_split[1]

    cols_to_extract = set()
    interested_node_dict = dict()
    for each_node in open(nodes_txt):
        each_node_split = each_node.strip().split()
        node_id = each_node_split[0]
        node_desc = None
        if len(each_node_split) >= 2:
            node_desc = each_node_split[1]
        interested_node_dict[node_id] = node_desc
        cols_to_extract.add('%s:x' % node_id)
        cols_to_extract.add('%s:n' % node_id)
        cols_to_extract.add('%s:p' % node_id)
        cols_to_extract.add('%s:m' % node_id)
        cols_to_extract.add('%s:g' % node_id)
        cols_to_extract.add('%s:l' % node_id)
        cols_to_extract.add('%s:d' % node_id)
        cols_to_extract.add('%s++' % node_id)
        cols_to_extract.add('%s--' % node_id)

    # transpose_count_op
    _, _, df_base, df_ext = sep_path_basename_ext(count_op_df_txt)
    df_txt_T = '%s/%s_T.%s' % (op_dir, df_base, df_ext)
    df_txt_T = '/Users/songweizhi/Desktop/Sponge_r226/14_Count/CountXXV_Parsimony_28_nodes_VIP/AOA_2383_arCOG_Parsimony_df_T.txt'

    # df = pd.read_csv(count_op_df_txt, sep='\t', header=0, index_col=0)
    # df_t = df.T
    # df_t.to_csv(df_txt_T, sep='\t')

    line_dict = dict()
    head_line = ''
    line_index = 0
    for each_line in open(df_txt_T):
        if line_index == 0:
            head_line = each_line.strip()
        else:
            each_line_split = each_line.strip().split()
            col_id = each_line_split[0]
            if col_id in cols_to_extract:
                node_id = col_id[:-2]
                if node_id not in line_dict:
                    line_dict[node_id] = []
                line_dict[node_id].append(each_line.strip())
        line_index += 1

    gain_dict = dict()
    loss_dict = dict()
    for each_node in line_dict:
        plot_title = each_node
        node_desc = interested_node_dict.get(each_node, None)
        sub_dir = '%s/%s' % (op_dir, each_node)
        if node_desc is not None:
            node_desc = node_desc.replace(' ', '_')
            plot_title = '%s: %s' % (each_node, node_desc)
            sub_dir = '%s/%s_%s' % (op_dir, each_node, node_desc)

        current_node_df_txt_tmp         = '%s/%s_df_tmp.txt'            % (sub_dir, each_node)
        current_node_df_txt             = '%s/%s_df.txt'                % (sub_dir, each_node)
        current_node_gain_txt           = '%s/%s_gain.txt'              % (sub_dir, each_node)
        current_node_loss_txt           = '%s/%s_loss.txt'              % (sub_dir, each_node)
        current_node_expansion_txt      = '%s/%s_expansion.txt'         % (sub_dir, each_node)
        current_node_contraction_txt    = '%s/%s_contraction.txt'       % (sub_dir, each_node)
        op_plot_cog                     = '%s/%s_arCOG_gain_loss.pdf'   % (sub_dir, each_node)

        os.system('mkdir %s' % sub_dir)

        node_value_list = line_dict[each_node]
        current_node_df_txt_tmp_handle = open(current_node_df_txt_tmp, 'w')
        current_node_df_txt_tmp_handle.write('%s\n'% head_line)
        current_node_df_txt_tmp_handle.write('\n'.join(node_value_list))
        current_node_df_txt_tmp_handle.close()
        current_node_df = pd.read_csv(current_node_df_txt_tmp, sep='\t', header=0, index_col=0)
        current_node_df_t = current_node_df.T
        current_node_df_t.to_csv(current_node_df_txt, sep='\t')
        os.system('rm %s' % current_node_df_txt_tmp)

        # extract gain and loss
        current_node_gain_txt_handle        = open(current_node_gain_txt, 'w')
        current_node_loss_txt_handle        = open(current_node_loss_txt, 'w')
        if export_expansion_contraction is True:
            current_node_expansion_txt_handle   = open(current_node_expansion_txt, 'w')
            current_node_contraction_txt_handle = open(current_node_contraction_txt, 'w')
        col_index = dict()
        line_num_index = 0
        family_gain_set = set()
        family_loss_set = set()
        family_expansion_set = set()
        family_contraction_set = set()
        for each_line in open(current_node_df_txt):
            line_num_index += 1
            line_split = each_line.strip().split('\t')
            if line_num_index == 1:
                col_index = {key[-2:]: (i+1) for i, key in enumerate(line_split)}
            else:
                family_id           = line_split[0]
                family_gain         = line_split[col_index[':g']]
                family_loss         = line_split[col_index[':l']]
                family_expansion    = line_split[col_index['++']]
                family_contraction  = line_split[col_index['--']]
                if len(fun_desc_dict) == 0:
                    if family_gain == '1':
                        current_node_gain_txt_handle.write('%s\n' % (family_id))
                        family_gain_set.add(family_id)
                    if family_loss == '1':
                        current_node_loss_txt_handle.write('%s\n' % (family_id))
                        family_loss_set.add(family_id)
                    if export_expansion_contraction is True:
                        if family_expansion == '1':
                            current_node_expansion_txt_handle.write('%s\n' % (family_id))
                            family_expansion_set.add(family_id)
                        if family_contraction == '1':
                            current_node_contraction_txt_handle.write('%s\n' % (family_id))
                            family_contraction_set.add(family_id)
                else:
                    if family_gain == '1':
                        current_node_gain_txt_handle.write('%s\t%s\n' % (family_id, fun_desc_dict.get(family_id, 'NA')))
                        family_gain_set.add(family_id)
                    if family_loss == '1':
                        current_node_loss_txt_handle.write('%s\t%s\n' % (family_id, fun_desc_dict.get(family_id, 'NA')))
                        family_loss_set.add(family_id)
                    if export_expansion_contraction is True:
                        if family_expansion == '1':
                            current_node_expansion_txt_handle.write('%s\t%s\n' % (family_id, fun_desc_dict.get(family_id, 'NA')))
                            family_expansion_set.add(family_id)
                        if family_contraction == '1':
                            current_node_contraction_txt_handle.write('%s\t%s\n' % (family_id, fun_desc_dict.get(family_id, 'NA')))
                            family_contraction_set.add(family_id)
        current_node_gain_txt_handle.close()
        current_node_loss_txt_handle.close()
        if export_expansion_contraction is True:
            current_node_expansion_txt_handle.close()
            current_node_contraction_txt_handle.close()

        gain_dict[each_node] = family_gain_set
        loss_dict[each_node] = family_loss_set

        # plot gain and loss
        if cog_db_dir is not None:
            cog_cate_list = ['C', 'D', 'E', 'F', 'G', 'H', 'I', 'J', 'K', 'L', 'M', 'O', 'P', 'Q', 'R', 'S', 'T', 'U', 'V', 'X']
            all_gain_loss_cate_set = set()
            gain_cate_dict = dict()
            for each_gain in family_gain_set:
                fun_desc = fun_desc_dict[each_gain]
                fun_cate_str = fun_desc.split('__')[0]
                for fun_cate in list(fun_cate_str):
                    if fun_cate not in gain_cate_dict:
                        gain_cate_dict[fun_cate] = 0
                    gain_cate_dict[fun_cate] += 1
                    all_gain_loss_cate_set.add(fun_cate)

            loss_cate_dict = dict()
            for each_loss in family_loss_set:
                fun_desc = fun_desc_dict[each_loss]
                fun_cate_str = fun_desc.split('__')[0]
                for fun_cate in list(fun_cate_str):
                    if fun_cate not in loss_cate_dict:
                        loss_cate_dict[fun_cate] = 0
                    loss_cate_dict[fun_cate] += 1
                    all_gain_loss_cate_set.add(fun_cate)

            label_list = []
            num_list_gain = []
            num_list_loss = []
            for each_cate in cog_cate_list:
                if each_cate in all_gain_loss_cate_set:
                    cate_desc = cog_cate_desc_dict[each_cate]
                    long_label = '%s - %s' % (each_cate, cate_desc)
                    long_label = long_label[:50]
                    label_list.append(long_label)
                    num_list_gain.append(gain_cate_dict.get(each_cate, 0))
                    num_list_loss.append(loss_cate_dict.get(each_cate, 0))
            get_bar_plot(num_list_gain, 'Gain', num_list_loss, 'Loss', label_list, plot_title, 'Number of arCOG', op_plot_cog)

    ####################################################################################################################

    gain_df_txt         = '%s/gain_df.txt'      % op_dir
    gain_df_txt_min2    = '%s/gain_df_min2.txt' % op_dir
    gain_df_txt_min3    = '%s/gain_df_min3.txt' % op_dir
    gain_df_txt_min4    = '%s/gain_df_min4.txt' % op_dir
    gain_df_txt_min5    = '%s/gain_df_min5.txt' % op_dir
    loss_df_txt         = '%s/loss_df.txt'      % op_dir
    loss_df_txt_min2    = '%s/loss_df_min2.txt' % op_dir
    loss_df_txt_min3    = '%s/loss_df_min3.txt' % op_dir
    loss_df_txt_min4    = '%s/loss_df_min4.txt' % op_dir
    loss_df_txt_min5    = '%s/loss_df_min5.txt' % op_dir

    interested_node_list_sorted = sorted(list(interested_node_dict.keys()))

    interested_node_list_sorted_with_desc = []
    for i in interested_node_list_sorted:
        i_desc = interested_node_dict[i]
        if i_desc is None:
            interested_node_list_sorted_with_desc.append(i)
        else:
            interested_node_list_sorted_with_desc.append('%s_%s' % (i, i_desc))

    gain_dict_by_fun = dict()
    for each_node in gain_dict:
        current_node_gain_set = gain_dict[each_node]
        for each_gain in current_node_gain_set:
            if each_gain not in gain_dict_by_fun:
                gain_dict_by_fun[each_gain] = set()
            gain_dict_by_fun[each_gain].add(each_node)

    loss_dict_by_fun = dict()
    for each_node in loss_dict:
        current_node_loss_set = loss_dict[each_node]
        for each_loss in current_node_loss_set:
            if each_loss not in loss_dict_by_fun:
                loss_dict_by_fun[each_loss] = set()
            loss_dict_by_fun[each_loss].add(each_node)

    dict_to_txt(gain_dict_by_fun, interested_node_list_sorted, interested_node_list_sorted_with_desc, fun_desc_dict, 1, gain_df_txt)
    dict_to_txt(gain_dict_by_fun, interested_node_list_sorted, interested_node_list_sorted_with_desc, fun_desc_dict, 2, gain_df_txt_min2)
    dict_to_txt(gain_dict_by_fun, interested_node_list_sorted, interested_node_list_sorted_with_desc, fun_desc_dict, 3, gain_df_txt_min3)
    dict_to_txt(gain_dict_by_fun, interested_node_list_sorted, interested_node_list_sorted_with_desc, fun_desc_dict, 4, gain_df_txt_min4)
    dict_to_txt(gain_dict_by_fun, interested_node_list_sorted, interested_node_list_sorted_with_desc, fun_desc_dict, 5, gain_df_txt_min5)
    dict_to_txt(loss_dict_by_fun, interested_node_list_sorted, interested_node_list_sorted_with_desc, fun_desc_dict, 1, loss_df_txt)
    dict_to_txt(loss_dict_by_fun, interested_node_list_sorted, interested_node_list_sorted_with_desc, fun_desc_dict, 2, loss_df_txt_min2)
    dict_to_txt(loss_dict_by_fun, interested_node_list_sorted, interested_node_list_sorted_with_desc, fun_desc_dict, 3, loss_df_txt_min3)
    dict_to_txt(loss_dict_by_fun, interested_node_list_sorted, interested_node_list_sorted_with_desc, fun_desc_dict, 4, loss_df_txt_min4)
    dict_to_txt(loss_dict_by_fun, interested_node_list_sorted, interested_node_list_sorted_with_desc, fun_desc_dict, 5, loss_df_txt_min5)

    fun_in_both_gain_and_loss_set = set()
    for each in gain_dict_by_fun:
        if each in loss_dict_by_fun:
            fun_in_both_gain_and_loss_set.add(each)

    for each_shared in fun_in_both_gain_and_loss_set:
        gain_by = gain_dict_by_fun[each_shared]
        loss_by = loss_dict_by_fun[each_shared]
        value_list = []
        value_list.append(each_shared)
        value_list.append('g%s' % len(gain_by))
        value_list.append('l%s' % len(loss_by))

        for each_node in interested_node_list_sorted:
            to_append = '-'
            if (each_node in gain_by) and (each_node in loss_by):
                to_append = 'g/l'
            elif (each_node in gain_by) and (each_node not in loss_by):
                to_append = 'g'
            elif (each_node not in gain_by) and (each_node in loss_by):
                to_append = 'l'
            value_list.append(to_append)
        print(value_list)








if __name__ == '__main__':

    countXXV_parser = argparse.ArgumentParser(usage=countXXV_usage)
    countXXV_parser.add_argument('-i',      required=True,                          help='count_op_df_txt')
    countXXV_parser.add_argument('-o',      required=True,                          help='output folder')
    countXXV_parser.add_argument('-id',     required=True,                          help='nodes_txt file')
    countXXV_parser.add_argument('-cog_db', required=False, default=None,           help='COG database dir')
    countXXV_parser.add_argument('-kegg',   required=False, default=None,           help='KEGG database dir')
    countXXV_parser.add_argument('-cazy',   required=False, default=None,           help='CAZy database dir')
    countXXV_parser.add_argument('-ec',     required=False, action="store_true",    help='export expansion/contraction info')
    countXXV_parser.add_argument('-f',      required=False, action="store_true",    help='force overwrite')
    args = vars(countXXV_parser.parse_args())
    countXXV(args)
