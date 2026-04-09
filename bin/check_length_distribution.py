import sys
import time
import numpy as np

print(time.strftime("%H:%M:%S"), "Initiated")

# Aim:
# Count number of reads of each length
# Allowed file types: bed, fastq, sam

# Note:
# 1) Only count the reads in bedfile composed with M, N symbols (not include such as: S, H, I, D)
# 2) Can auto detect file type by recognizing file name extension

# Input:
# sys.argv[1] = ed file (reads align to genome)
# sys.argv[2] = fastq (or bed or sam)

# Update:
# 4.1: Eliminate the progress bar
# 4.2: Make read length AVG and STDEV
# 4.3: Update the code suitable for Python 3.7.15 and Fix memory issues by processing files line by line instead of loading them into memory.

# Part I: Identify the file type
if len(sys.argv) < 3:
    print("Please provide both input file and file type.")
    sys.exit(1)

# Auto-detect file type if not provided
if len(sys.argv) == 3:
    filename = sys.argv[1]
    if filename.endswith('.bed'):
        file_type = 'bed'
    elif filename.endswith('.fastq') or filename.endswith('.fq'):
        file_type = 'fastq'
    elif filename.endswith('.sam'):
        file_type = 'sam'
    else:
        print("Unsupported file type. Please specify manually.")
        sys.exit(1)
else:
    file_type = sys.argv[2]

print(f"File type: {file_type}")

# Part II: Function for each type of file to count reads number

# Part II.I: For BED file -- extract the length of read from CIGAR string and exclude non-M,N reads
def digit_extractor_new(CS, Count_if_before_these=('M', 'N')):
    """Extract the number before symbol("M", "N"). To extract the read length from CIGAR string."""
    lst = []
    digit = ""
    for i in CS:
        if i.isdigit():
            digit += i
        else:
            if i in Count_if_before_these and digit != "":
                lst.append(int(digit))
                digit = ''
            else:
                digit = ''
    return lst

print(time.strftime("%H:%M:%S"), "Counting...")

def for_bed_file(filepath):
    dict_len_count = {}
    dict_otherCS = {}  # Dict to collect unusual read counts
    list_allowed_cigar_string = ['M', 'N']  # Allow include read with these symbols in CIGAR string
    count = 0
    with open(filepath, "r") as inp_bed:
        for line in inp_bed:
            count += 1
            i = line.strip("\n").split("\t")
            unusual_string = ''
            for x in sorted(set(i[6])):
                if (x.isdigit() == False) and (x not in list_allowed_cigar_string):
                    unusual_string += x
            if (unusual_string != '') and (unusual_string not in dict_otherCS.keys()):
                dict_otherCS[unusual_string] = 1
            elif (unusual_string != '') and (unusual_string in dict_otherCS.keys()):
                dict_otherCS[unusual_string] += 1
            elif unusual_string == '':
                leng = sum(digit_extractor_new(i[6]))
                if leng not in dict_len_count.keys():
                    dict_len_count[leng] = 1
                else:
                    dict_len_count[leng] += 1
    with open(filepath + "_count_each_length.txt", 'w') as output_count:
        output_count.write(str(sys.argv) + '\n')
        output_count.write(str(dict_otherCS) + '\n')
        output_count.write('Total reads:\t' + str(count) + '\n')
        output_count.write('Total reads counted into each length:\t' + str(sum(dict_len_count.values())) + '\n')
        len_AVG = sum([x * dict_len_count[x] for x in dict_len_count.keys()]) / sum(dict_len_count.values())
        len_STDEV = (sum([((x - len_AVG) ** 2) * dict_len_count[x] for x in dict_len_count.keys()]) / sum(dict_len_count.values())) ** 0.5
        output_count.write('Length_avg:\t%s\nLength_stdev:\t%s\n' % (len_AVG, len_STDEV))
        output_count.write('Read_length\tRead_count\n')
        for L in sorted(dict_len_count.keys()):
            output_count.write("%s\t%s\n" % (L, dict_len_count[L]))
    print()
    print(dict_otherCS)
    print("Total reads: ", count)

def for_fq_file(filepath):
    count = 0
    dict_len_count = {}
    with open(filepath, 'r') as inpfq:
        for line in inpfq:
            if line.startswith('@'):
                count += 1
                seq_line = next(inpfq).strip('\n').strip('\r')
                leng = len(seq_line)
                if leng not in dict_len_count.keys():
                    dict_len_count[leng] = 1
                else:
                    dict_len_count[leng] += 1
                # Skip the next two lines (quality and optional line)
                next(inpfq)
                next(inpfq)
    with open(filepath + "_count_each_length.txt", 'w') as output_count:
        output_count.write(str(sys.argv) + '\n')
        output_count.write('Total counted reads: ' + str(sum(dict_len_count.values())) + '\n')
        output_count.write('Read_length\tRead_count\n')
        len_AVG = sum([x * dict_len_count[x] for x in dict_len_count.keys()]) / sum(dict_len_count.values())
        len_STDEV = (sum([((x - len_AVG) ** 2) * dict_len_count[x] for x in dict_len_count.keys()]) / sum(dict_len_count.values())) ** 0.5
        output_count.write('Length_avg:\t%s\nLength_stdev:\t%s\n' % (len_AVG, len_STDEV))
        for L in sorted(dict_len_count.keys()):
            output_count.write("%s\t%s\n" % (L, dict_len_count[L]))
    print()
    print("Total reads: ", count)

def for_sam_file(filepath):
    count = 0
    dict_len_count = {}
    with open(filepath, 'r') as inpsam:
        for line in inpsam:
            if not line.startswith('@'):  # Skip SAM header lines
                count += 1
                i = line.split('\t')
                if len(i) > 9:  # Ensure the line has enough fields
                    leng = len(i[9])
                    if leng not in dict_len_count.keys():
                        dict_len_count[leng] = 1
                    else:
                        dict_len_count[leng] += 1
    with open(filepath + "_count_each_length.txt", 'w') as output_count:
        output_count.write('Read_length\tRead_count\n')
        len_AVG = sum([x * dict_len_count[x] for x in dict_len_count.keys()]) / sum(dict_len_count.values())
        len_STDEV = (sum([((x - len_AVG) ** 2) * dict_len_count[x] for x in dict_len_count.keys()]) / sum(dict_len_count.values())) ** 0.5
        output_count.write('Length_avg:\t%s\nLength_stdev:\t%s\n' % (len_AVG, len_STDEV))
        for L in sorted(dict_len_count.keys()):
            output_count.write("%s\t%s\n" % (L, dict_len_count[L]))
    print()
    print("Total reads: ", sum(dict_len_count.values()))

if file_type == 'bed':
    for_bed_file(sys.argv[1])
elif file_type in ['fastq', 'fq']:
    for_fq_file(sys.argv[1])
elif file_type == 'sam':
    for_sam_file(sys.argv[1])

print()
print(time.strftime("%H:%M:%S"), "Completed!")
