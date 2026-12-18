import pandas as pd

SAMPLES_DF = pd.read_csv(config["samples"], sep="\t", dtype=str).set_index("sample", drop=False)
SAMPLES = list(SAMPLES_DF.index)
REF = config["reference"]["fasta"]
REF_DICT = REF.rsplit(".", 1)[0] + ".dict"
THREADS = config["threads"]


def fastq(wc, read):
    return SAMPLES_DF.loc[wc.sample, read]


def read_group(wc):
    s = SAMPLES_DF.loc[wc.sample]
    return rf"@RG\tID:{s['sample']}.{s['library']}\tSM:{s['sample']}\tLB:{s['library']}\tPL:{s['platform']}"


wildcard_constraints:
    sample="|".join(SAMPLES),
    read="R1|R2",
    vartype="SNP|INDEL",
