# # align PALSS consensuses to original haplotypes
# #######################################################################
# rule index_haplotypes:
#     input:
#         fa=pjoin(WD, sample + "-haps.fa"),
#     output:
#         pjoin(WD, sample + "-haps.fa.sa"),
#     conda:
#         "../envs/bwa.yaml"
#     shell:
#         """
#         bwa index {input.fa}
#         """


# rule align_consensuses_to_haplotypes:
#     input:
#         hfa=pjoin(WD, sample + "-haps.fa"),
#         hsa=pjoin(WD, sample + "-haps.fa.sa"),
#         qfa=pjoin(
#             WD, "palss", "n{n}", "cov{cov}", "anchoredconsensus-{graph}.d{d}.w{w}.fa"
#         ),
#     output:
#         bam=pjoin(
#             WD,
#             "palss",
#             "n{n}",
#             "cov{cov}",
#             "anchoredconsensus-{graph}.d{d}.w{w}.to-contigs.bam",
#         ),
#     conda:
#         "../envs/bwa.yaml"
#     threads: workflow.cores
#     shell:
#         """
#         bwa mem -t{threads} {input.hfa} {input.qfa} | samtools view -bS | samtools sort > {output.bam}
#         samtools index {output.bam}
#         """


# Get novel vertices and edges from graphs
rule get_novel_palss:
    input:
        gfa=pjoin(WD, "n{n}", "cov{cov}", "palss", "augmented-{graph}.d{d}.w{w}.gfa"),
    output:
        txt=pjoin(
            WD,
            "n{n}",
            "cov{cov}",
            "palss",
            "augmented-{graph}.d{d}.w{w}.gfa.novel.txt",
        ),
    threads: workflow.cores / 4
    shell:
        """
        python3 ./utils/get_novel.py {input.gfa} >{output.txt}
        """


rule get_novel_mgcactus:
    input:
        gfa=pjoin(WD, "n{n}", "cov{cov}", "mgcactus", "pangenome-mgcactus.gfa"),
    output:
        txt=pjoin(
            WD, "n{n}", "cov{cov}", "mgcactus", "pangenome-mgcactus.gfa.novel.txt"
        ),
    threads: workflow.cores / 4
    shell:
        """
        python3 ./utils/get_novel.py --sample {sample} {input.gfa} >{output.txt}
        """


rule get_novel_mgcactus_real:
    input:
        gfa=pjoin(WD, "n{n}", "mgcactus", "pangenome-mgcactus-real.gfa"),
    output:
        txt=pjoin(WD, "n{n}", "mgcactus", "pangenome-mgcactus-real.gfa.novel.txt"),
    threads: workflow.cores / 4
    shell:
        """
        python3 ./utils/get_novel.py --sample {sample} {input.gfa} >{output.txt}
        """


rule get_novel_original:
    input:
        gfa=pjoin(WD, "n{n}", "pangenome-{graph}.gfa"),
    output:
        txt=pjoin(WD, "n{n}", "pangenome-{graph}.gfa.novel.txt"),
    threads: workflow.cores / 4
    shell:
        """
        python3 ./utils/get_novel.py --sample {sample} {input.gfa} >{output.txt}
        """


# Split true contigs and align to all graphs and reference
#######################################################################


rule split_haplotypes:
    input:
        fa=pjoin(WD, sample + "-haps.fa"),
    output:
        fa=pjoin(WD, sample + "-haps.{size}-overlapping.fa"),
    shell:
        """
        python3 ./utils/split_haplotypes.py {input.fa} {wildcards.size} >{output.fa}
        """


rule hapsegs_to_original:
    input:
        gfa=pjoin(WD, "n{n}", "pangenome-{graph}.gfa"),
        fa=rules.split_haplotypes.output.fa,
    output:
        gaf=pjoin(WD, "n{n}", "truecontigs-aln", "original-{graph}.{size}.gaf"),
    conda:
        "../envs/graphaligner.yaml"
    threads: workflow.cores / 2
    shell:
        """
        {GRAPHALIGNER_BIN} --graph {input.gfa} --reads {input.fa} --alignments-out {output.gaf} --preset vg --threads {threads}
        """


rule hapsegs_to_palss:
    input:
        gfa=pjoin(WD, "n{n}", "cov{cov}", "palss", "augmented-{graph}.d{d}.w{w}.gfa"),
        fa=rules.split_haplotypes.output.fa,
    output:
        gaf=pjoin(
            WD,
            "n{n}",
            "truecontigs-aln",
            "palss-{graph}.d{d}.w{w}.cov{cov}.{size}.gaf",
        ),
    conda:
        "../envs/graphaligner.yaml"
    threads: workflow.cores / 2
    shell:
        """
        {GRAPHALIGNER_BIN} --graph {input.gfa} --reads {input.fa} --alignments-out {output.gaf} --preset vg --threads {threads}
        """


rule hapsegs_to_mgc:
    input:
        gfa=pjoin(WD, "n{n}", "cov{cov}", "mgcactus", "pangenome-mgcactus.gfa"),
        fa=rules.split_haplotypes.output.fa,
    output:
        gaf=pjoin(WD, "n{n}", "truecontigs-aln", "mgcactus.cov{cov}.{size}.gaf"),
    conda:
        "../envs/graphaligner.yaml"
    threads: workflow.cores / 2
    shell:
        """
        {GRAPHALIGNER_BIN} --graph {input.gfa} --reads {input.fa} --alignments-out {output.gaf} --preset vg --threads {threads}
        """


# rule hapsegs_to_mgc_haploid:
#     input:
#         gfa=pjoin(WD, "n{n}", "cov{cov}", "mgcactus", "pangenome-mgcactus-haploid.gfa"),
#         fa=rules.split_haplotypes.output.fa,
#     output:
#         gaf=pjoin(WD, "n{n}", "truecontigs-aln", "mgcactus-haploid.cov{cov}.{size}.gaf"),
#     conda:
#         "../envs/graphaligner.yaml"
#     threads: workflow.cores / 2
#     shell:
#         """
#         {GRAPHALIGNER_BIN} --graph {input.gfa} --reads {input.fa} --alignments-out {output.gaf} --preset vg --threads {threads}
#         """


# rule hapsegs_to_mgcunchop:
#     input:
#         gfa=pjoin(WD, "n{n}", "cov{cov}", "mgcactus", "pangenome-mgcactus.unchop.gfa"),
#         fa=rules.split_haplotypes.output.fa,
#     output:
#         gaf=pjoin(WD, "n{n}", "truecontigs-aln", "mgcactus-unchop.cov{cov}.{size}.gaf"),
#     conda:
#         "../envs/graphaligner.yaml"
#     threads: workflow.cores / 2
#     shell:
#         """
#         {GRAPHALIGNER_BIN} --graph {input.gfa} --reads {input.fa} --alignments-out {output.gaf} --preset vg --threads {threads}
#         """


rule hapsegs_to_mgcreal:
    input:
        gfa=pjoin(WD, "n{n}", "mgcactus", "pangenome-mgcactus-real.gfa"),
        fa=rules.split_haplotypes.output.fa,
    output:
        gaf=pjoin(WD, "n{n}", "truecontigs-aln", "mgcactus-real.{size}.gaf"),
    conda:
        "../envs/graphaligner.yaml"
    threads: workflow.cores / 2
    shell:
        """
        {GRAPHALIGNER_BIN} --graph {input.gfa} --reads {input.fa} --alignments-out {output.gaf} --preset vg --threads {threads}
        """


# rule hapsegs_to_mgcrealunchop:
#     input:
#         gfa=pjoin(
#             WD, "n{n}", "mgcactus-real", "pangenome-mgcactus.unchop.gfa"
#         ),
#         fa=rules.split_haplotypes.output.fa,
#     output:
#         gaf=pjoin(
#             WD, "n{n}", "truecontigs-aln", "mgcactus-real-unchop.{size}.gaf"
#         ),
#     conda:
#         "../envs/graphaligner.yaml"
#     threads: workflow.cores / 2
#     shell:
#         """
#         {GRAPHALIGNER_BIN} --graph {input.gfa} --reads {input.fa} --alignments-out {output.gaf} --preset vg --threads {threads}
#         """


rule hapsegs_to_ref:
    input:
        fa=FA,
        qfa=rules.split_haplotypes.output.fa,
    output:
        bam=pjoin(WD, sample + "-haps.{size}-overlapping.bam"),
    conda:
        "../envs/minimap2.yaml"
    threads: workflow.cores / 2
    shell:
        """
        minimap2 -t{threads} --MD -ax asm5 --eqx {input.fa} {input.qfa} | samtools view -bS | samtools sort >{output.bam}
        samtools index {output.bam}
        """
