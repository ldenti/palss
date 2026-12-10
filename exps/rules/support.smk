### SUPPORT (AKA PRECISION)
rule get_support:
    input:
        expand(
            pjoin(WD, "n{n}", "tables-supp", "{graph}.{size}.csv"),
            n=Ns,
            graph=["full", "oneout"],
            size=SIZES,
        ),
        expand(
            pjoin(WD, "n{n}", "tables-supp", "mgc.cov{cov}.{size}.csv"),
            n=Ns,
            cov=coverages,
            size=SIZES,
        ),
        expand(
            pjoin(WD, "n{n}", "tables-supp", "mgc-real.{size}.csv"),
            n=Ns,
            size=SIZES,
        ),
        #expand(
        #    pjoin(WD, "n{n}", "tables-supp", "mgc-haploid.cov{cov}.{size}.csv"),
        #    n=Ns,
        #    cov=coverages,
        #    size=SIZES,
        #),
        #
        expand(
            pjoin(
                WD,
                "n{n}",
                "tables-supp",
                "palss-{graph}.d{d}.w{w}.cov{cov}.{size}.csv",
            ),
            n=Ns,
            cov=coverages,
            graph=["oneout"],
            d=Ds,
            w=Ws,
            size=SIZES,
        ),
    output:
        pjoin(WD, "support.csv"),
    shell:
        """
        head -1 {input[0]} >{output}
        for i in {input}; do sed '1d' $i; done >>{output}
        """


rule get_support_original:
    input:
        gfa=pjoin(WD, "n{n}", "pangenome-{graph}.gfa"),
        novel=pjoin(WD, "n{n}", "pangenome-{graph}.gfa.novel.txt"),
        gaf=pjoin(WD, "n{n}", "truecontigs-aln", "original-{graph}.{size}.gaf"),
        bed=BED,
    output:
        csv=pjoin(WD, "n{n}", "tables-supp", "{graph}.{size}.csv"),
    conda:
        "../envs/intervaltree.yaml"
    threads: workflow.cores / 4
    params:
        cov=",".join([str(x) for x in coverages]),
    shell:
        """
        python3 ./utils/get_support.py --tool original-{wildcards.graph} -l {wildcards.size} -c {params.cov} -n {wildcards.n} {input.novel} {input.gaf} >{output.csv}.unflagged
        python3 ./utils/flag_vertices.py {input.gfa} {output.csv}.unflagged {input.bed} >{output.csv}
        """


#######


rule get_support_mgc:
    input:
        gfa=pjoin(WD, "n{n}", "cov{cov}", "mgcactus", "pangenome-mgcactus.gfa"),
        novel=pjoin(
            WD, "n{n}", "cov{cov}", "mgcactus", "pangenome-mgcactus.gfa.novel.txt"
        ),
        gaf=pjoin(WD, "n{n}", "truecontigs-aln", "mgcactus.cov{cov}.{size}.gaf"),
        bed=BED,
    output:
        csv=pjoin(WD, "n{n}", "tables-supp", "mgc.cov{cov}.{size}.csv"),
    conda:
        "../envs/intervaltree.yaml"
    threads: workflow.cores / 4
    shell:
        """
        python3 ./utils/get_support.py --tool mgcactus -l {wildcards.size} -c {wildcards.cov} -n {wildcards.n} {input.novel} {input.gaf} >{output.csv}.unflagged
        python3 ./utils/flag_vertices.py {input.gfa} {output.csv}.unflagged {input.bed} >{output.csv}
        """


# rule get_support_mgc_haploid:
#     input:
#         gfa=pjoin(WD, "n{n}", "cov{cov}", "mgcactus", "pangenome-mgcactus-haploid.gfa"),
#         gaf=pjoin(WD, "n{n}", "truecontigs-aln", "mgcactus-haploid.cov{cov}.{size}.gaf"),
#         bed=BED,
#     output:
#         csv=pjoin(WD, "n{n}", "tables-supp", "mgc-haploid.cov{cov}.{size}.csv"),
#     conda:
#         "../envs/intervaltree.yaml"
#     threads: workflow.cores / 4
#     shell:
#         """
#         python3 ./utils/get_support.py -t mgcactus-haploid -l {wildcards.size} -c {wildcards.cov} -s {sample} -n {wildcards.n} {input.gfa} {input.gaf} > {output.csv}.unflagged
#         python3 ./utils/flag_vertices.py {input.gfa} {output.csv}.unflagged {input.bed} > {output.csv}
#         """

# rule get_support_mgcunchop:
#     input:
#         gfa=pjoin(WD, "mgcactus", "n{n}", "cov{cov}", "pangenome-mgcactus.unchop.gfa"),
#         gaf=pjoin(WD, "n{n}", "truecontigs-aln", "mgcactus-unchop.cov{cov}.{size}.gaf"),
#         bed=BED,
#     output:
#         csv=pjoin(WD, "n{n}", "tables-supp", "mgc-unchop.cov{cov}.{size}.csv"),
#     conda:
#         "../envs/intervaltree.yaml"
#     threads: workflow.cores / 4
#     shell:
#         """
#         python3 ./utils/get_support.py -t mgcactus-unchop -l {wildcards.size} -c {wildcards.cov} -s {sample} -n {wildcards.n} {input.gfa} {input.gaf} > {output.csv}.unflagged
#         python3 ./utils/flag_vertices.py {input.gfa} {output.csv}.unflagged {input.bed} > {output.csv}
#         """


rule get_support_mgcreal:
    input:
        gfa=pjoin(WD, "n{n}", "mgcactus", "pangenome-mgcactus-real.gfa"),
        novel=pjoin(WD, "n{n}", "mgcactus", "pangenome-mgcactus-real.gfa.novel.txt"),
        gaf=pjoin(WD, "n{n}", "truecontigs-aln", "mgcactus-real.{size}.gaf"),
        bed=BED,
    output:
        csv=pjoin(WD, "n{n}", "tables-supp", "mgc-real.{size}.csv"),
    conda:
        "../envs/intervaltree.yaml"
    threads: workflow.cores / 4
    params:
        cov=",".join([str(x) for x in coverages]),
    shell:
        """
        python3 ./utils/get_support.py --tool mgcactus-real -l {wildcards.size} -c {params.cov} -n {wildcards.n} {input.novel} {input.gaf} >{output.csv}.unflagged
        python3 ./utils/flag_vertices.py {input.gfa} {output.csv}.unflagged {input.bed} >{output.csv}
        """


#######


rule get_support_palss:
    input:
        gfa=pjoin(WD, "n{n}", "cov{cov}", "palss", "augmented-{graph}.d{d}.w{w}.gfa"),
        novel=pjoin(
            WD,
            "n{n}",
            "cov{cov}",
            "palss",
            "augmented-{graph}.d{d}.w{w}.gfa.novel.txt",
        ),
        gaf=pjoin(
            WD,
            "n{n}",
            "truecontigs-aln",
            "palss-{graph}.d{d}.w{w}.cov{cov}.{size}.gaf",
        ),
        bed=BED,
    output:
        csv=pjoin(
            WD,
            "n{n}",
            "tables-supp",
            "palss-{graph}.d{d}.w{w}.cov{cov}.{size}.csv",
        ),
    conda:
        "../envs/intervaltree.yaml"
    threads: workflow.cores / 4
    shell:
        """
        python3 ./utils/get_support.py --tool palss-d{wildcards.d}-w{wildcards.w} -l {wildcards.size} -c {wildcards.cov} -n {wildcards.n} {input.novel} {input.gaf} >{output.csv}.unflagged
        python3 ./utils/flag_vertices.py {input.gfa} {output.csv}.unflagged {input.bed} >{output.csv}
        """
