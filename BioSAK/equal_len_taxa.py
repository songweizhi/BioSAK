
file_in  = '/Users/songweizhi/Desktop/SMP/Host_Tree_Sponge__Ids_Shan_vs_Tom_data_vs_metadata_20260913_updated/Sponge_tree_28S_taxa.txt'
file_out = '/Users/songweizhi/Desktop/SMP/Host_Tree_Sponge__Ids_Shan_vs_Tom_data_vs_metadata_20260913_updated/Sponge_tree_28S_taxa_equal_len.txt'

file_in  = '/Users/songweizhi/Desktop/SMP/Host_Tree_Sponge__Ids_Shan_vs_Tom_data_vs_metadata_20260913_updated/Sponge_tree_COI/GUVUHS1H014-Alignment_formatted_ref_accession_meta/combined_organism.txt'
file_out = '/Users/songweizhi/Desktop/SMP/Host_Tree_Sponge__Ids_Shan_vs_Tom_data_vs_metadata_20260913_updated/Sponge_tree_COI/GUVUHS1H014-Alignment_formatted_ref_accession_meta/combined_organism_equal_len.txt'

file_in  = '/Users/songweizhi/Desktop/SMP/Host_Tree_Sponge__Ids_Shan_vs_Tom_data_vs_metadata_20260913_updated/Sponge_tree_COI/GUVUHS1H014-Alignment_formatted_ref_accession_meta/combined_organism.txt'
file_out = '/Users/songweizhi/Desktop/SMP/Host_Tree_Sponge__Ids_Shan_vs_Tom_data_vs_metadata_20260913_updated/Sponge_tree_COI/GUVUHS1H014-Alignment_formatted_ref_accession_meta/combined_organism_equal_len.txt'


ranks_to_keep_list = ['o', 'f', 'g', 's']


max_len_dict = dict()
for each_line in open(file_in):
    each_line_split = each_line.strip().split('\t')
    tax_str = each_line_split[1]
    tax_str_split = tax_str.split(';')
    for each_rank in tax_str_split:
        current_rank = each_rank.split('__')[0]
        current_rank_len = len(each_rank)
        if current_rank not in max_len_dict:
            max_len_dict[current_rank] = 0
        if current_rank_len > max_len_dict[current_rank]:
            max_len_dict[current_rank] = current_rank_len
print(max_len_dict)

file_out_handle = open(file_out, 'w')
for each_line in open(file_in):
    each_line_split = each_line.strip().split('\t')
    seq_id  = each_line_split[0]
    seq_id_short = seq_id
    # if '_NODE_' in seq_id_short:
    #     seq_id_short = seq_id_short.split('_NODE_')[0]

    tax_str = each_line_split[1]
    tax_str_split = tax_str.split(';')
    tax_str_list = []
    for each_rank in tax_str_split:
        rank_str = each_rank.split('__')[0]
        if rank_str in ranks_to_keep_list:
            each_rank_max_len = max_len_dict.get(each_rank.split('__')[0])
            each_rank_with_under_score = '%s%s' % (each_rank, '_'*(each_rank_max_len - len(each_rank)))
            tax_str_list.append(each_rank_with_under_score)
    tax_str_new = ';'.join(tax_str_list)
    print(tax_str_new)
    file_out_handle.write('%s\t%s (%s)\n' % (seq_id, tax_str_new, seq_id_short))
file_out_handle.close()
