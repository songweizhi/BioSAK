import numpy as np

df_txt      = '/Users/songweizhi/Desktop/Sponge_r232/13_Abundance_by_mapping/abd_nonhost_736.txt'
df_txt_log  = '/Users/songweizhi/Desktop/Sponge_r232/13_Abundance_by_mapping/abd_nonhost_736_log.txt'

df_txt      = '/Users/songweizhi/Desktop/Sponge_r232/13_Abundance_by_mapping/abd_host_298.txt'
df_txt_log  = '/Users/songweizhi/Desktop/Sponge_r232/13_Abundance_by_mapping/abd_host_298_log.txt'

df_txt_log_handle = open(df_txt_log, 'w')
line_index = 0
for each_line in open(df_txt):
    each_line_split = each_line.strip().split('\t')
    if line_index == 0:
        df_txt_log_handle.write(each_line)
    else:
        log_value_list = []
        log_value_list.append(each_line_split[0])
        for each_value in each_line_split[1:]:
            each_value = float(each_value)
            each_value_log = 'na'
            if each_value != 0:
                each_value_log = np.log10(each_value)
                each_value_log = float("{0:.4f}".format(each_value_log))
                each_value_log = str(each_value_log)
            log_value_list.append(each_value_log)
        df_txt_log_handle.write('%s\n' % '\t'.join(log_value_list))
    line_index += 1
df_txt_log_handle.close()
