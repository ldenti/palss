from os.path import join as pjoin

WD = config["wd"]
#
FA = config["fa"]
FQ1 = config["fq1"]
FQ2 = config["fq2"]
#
GBZ = config["gbz"]
GFA = config["gfa"] if "gfa" in config else GBZ[:-4] + ".gfa"
FMD = config["fmd"] if "fmd" in config else pjoin(WD, "palss", "pangenome.fmd")
SKT = config["skt"] if "skt" in config else pjoin(WD, "palss", "pangenome.skt")
#
HAPS = config["haps"]


rule run:
    input:
        pjoin(WD, "nm-reads.1.csv"),
        pjoin(WD, "nm-reads.2.csv"),


rule build_nm_table:
    input:
        gaf=pjoin(WD, "reads-{x}", "reads_to_original.gaf"),
        palss=pjoin(WD, "reads-{x}", "reads_to_palss.gaf"),
        refbam=pjoin(WD, "reads-{x}", "reads_to_reference.bam"),
        hapbam=pjoin(WD, "reads-{x}", "reads_to_assembly.bam"),
    output:
        pjoin(WD, "nm-reads.{x}.csv"),
    conda:
        "./envs/pysam.yaml"
    shell:
        """
        python3 ./utils/get_nm_table.py --gaf original {input.gaf} \
            palss {input.palss} \
            --bam reference {input.refbam} \
            assembly {input.hapbam} >{output}
        """


rule gbz2gfa:
    input:
        GBZ,
    output:
        GFA,
    shell:
        """
        vg view {input} >{output}
        """


### PALSS ############################################################
rule hifiasm_ec:
    input:
        fq=FQ1,
    output:
        fa=pjoin(WD, "reads.ec.fa"),
    log:
        time=pjoin(WD, "times", "hifiasm-ec.time"),
        log=pjoin(WD, "hifiasm-ec.log"),
    conda:
        "./envs/hifiasm.yaml"
    threads: workflow.cores
    params:
        prefix=pjoin(WD, "reads"),
    shell:
        """
        /usr/bin/time -vo {log.time} hifiasm -t{threads} --write-ec --bin-only {input.fq} -o {params.prefix} 2>{log.log}
        """


rule palss_sketch:
    input:
        gbz=GBZ,
    output:
        skt=SKT,
    log:
        time=pjoin(WD, "times", "palss-sketch.time"),
    threads: workflow.cores
    shell:
        """
        /usr/bin/time -vo {log.time} ../palss sketch -@{threads} -w {WD}/sketch.tmp {input.gbz} >{output.skt}
        """


rule palss_fmd:
    input:
        gbz=GBZ,
    output:
        fmd=FMD,
    log:
        time=pjoin(WD, "times", "palss-fmd.time"),
    threads: workflow.cores
    shell:
        """
        /usr/bin/time -vo {log.time} sh -c 'LD_LIBRARY_PATH="$PWD/../lib" ../build/gbwtgraph-prefix/src/gbwtgraph/bin/gbz_extract {input.gbz} | ../build/rb3-prefix/src/rb3/ropebwt3 build -t {threads} -Ld - > {output.fmd}'
        """


rule palss_search:
    input:
        gbz=GBZ,
        skt=SKT,
        fmd=FMD,
        reads=pjoin(WD, "reads.ec.fa"),
    output:
        sfs=pjoin(WD, "palss", "specific_strings.txt"),
    log:
        time=pjoin(WD, "times", "palss-search.time"),
    threads: workflow.cores
    shell:
        """
        /usr/bin/time -vo {log.time} ../palss sfs -@{threads} {input.gbz} {input.skt} {input.fmd} {input.reads} >{output.sfs}
        """


rule palss_align:
    input:
        gbz=GBZ,
        sfs=pjoin(WD, "palss", "specific_strings.txt"),
    output:
        gaf=pjoin(WD, "palss", "consensus.gaf"),
    log:
        time=pjoin(WD, "times", "palss-align.time"),
    threads: workflow.cores
    shell:
        """
        /usr/bin/time -vo {log.time} ../palss align -@{threads} {input.gbz} {input.sfs} >{output.gaf}
        """


rule palss_augment:
    input:
        gbz=GBZ,
        gaf=pjoin(WD, "palss", "consensus.gaf"),
    output:
        gfa=pjoin(WD, "palss", "pangenome-augmented.gfa"),
    log:
        time=pjoin(WD, "times", "palss-augment.time"),
        log=pjoin(WD, "palss", "augmentation.log"),
    threads: 4  # workflow.cores
    params:
        wd=pjoin(WD, "palss", "augment-wd"),
    shell:
        """
        /usr/bin/time -vo {log.time} ../palss augment -c -f -s2 -@{threads} -w {params.wd} {input.gbz} {input.gaf} >{output.gfa} 2>{log.log}
        """


### MINIMAP2 #########################################################
rule minimap2:
    input:
        fa=FA,
        fq=lambda wildcards: FQ1 if wildcards.x == "1" else FQ2,
    output:
        bam=pjoin(WD, "reads-{x}", "reads_to_reference.bam"),
    conda:
        "./envs/minimap2.yaml"
    threads: workflow.cores / 2
    shell:
        """
        minimap2 -ax map-hifi --MD --eqx -t{threads} {input.fa} {input.fq} | samtools view -bS | samtools sort >{output.bam}
        samtools index {output.bam}
        """


rule minimap2_reads_to_assembly:
    input:
        fa=HAPS,
        fq=lambda wildcards: FQ1 if wildcards.x == "1" else FQ2,
    output:
        bam=pjoin(WD, "reads-{x}", "reads_to_assembly.bam"),
    conda:
        "./envs/minimap2.yaml"
    threads: workflow.cores / 2
    shell:
        """
        minimap2 -ax map-hifi --MD --eqx -t{threads} {input.fa} {input.fq} | samtools view -bS | samtools sort >{output.bam}
        samtools index {output.bam}
        """


### READS GRAPHALIGNER ###############################################
rule ga_hprc:
    input:
        gfa=GFA,
        fq=lambda wildcards: FQ1 if wildcards.x == "1" else FQ2,
    output:
        gaf=pjoin(WD, "reads-{x}", "reads_to_original.gaf"),
    conda:
        "./envs/graphaligner.yaml"
    threads: workflow.cores / 3
    shell:
        """
        GraphAligner --graph {input.gfa} --reads {input.fq} --alignments-out {output.gaf} --preset vg --threads {threads}
        """


rule ga_palss:
    input:
        gfa=pjoin(WD, "palss", "pangenome-augmented.gfa"),
        fq=lambda wildcards: FQ1 if wildcards.x == "1" else FQ2,
    output:
        gaf=pjoin(WD, "reads-{x}", "reads_to_palss.gaf"),
    conda:
        "./envs/graphaligner.yaml"
    threads: workflow.cores / 3
    shell:
        """
        GraphAligner --graph {input.gfa} --reads {input.fq} --alignments-out {output.gaf} --preset vg --threads {threads}
        """
