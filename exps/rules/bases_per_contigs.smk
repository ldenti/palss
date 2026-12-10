### BASES PER CONTIG
rule get_bases_per_contig:
    input:
        expand(
            pjoin(WD, "n{n}", "tables-bpc", "full.{size}.csv"),
            n=Ns,
            size=SIZES,
        ),
        #
        expand(
            pjoin(WD, "n{n}", "tables-bpc", "mgc.cov{cov}.{size}.csv"),
            n=Ns,
            cov=coverages,
            size=SIZES,
        ),
        expand(
            pjoin(WD, "n{n}", "tables-bpc", "mgc-real.{size}.csv"),
            n=Ns,
            size=SIZES,
        ),
        #
        expand(
            pjoin(
                WD,
                "n{n}",
                "tables-bpc",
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
        pjoin(WD, "bpc.csv"),
    shell:
        """
        head -1 {input[0]} >{output}
        # echo "tool,n,c,l,contig,nm,nv,nb" >{output}
        for i in {input}; do sed '1d' $i; done >>{output}
        """


rule get_bpc_original:
    input:
        novel=pjoin(WD, "n{n}", "pangenome-{graph}.gfa.novel.txt"),
        gaf=pjoin(WD, "n{n}", "truecontigs-aln", "original-{graph}.{size}.gaf"),
    output:
        csv=pjoin(WD, "n{n}", "tables-bpc", "{graph}.{size}.csv"),
    threads: workflow.cores / 4
    params:
        cov=",".join([str(x) for x in coverages]),
    shell:
        """
        python3 ./utils/novelbases_per_contig.py --tool original-{wildcards.graph} -n {wildcards.n} -c {params.cov} -l {wildcards.size} {input.novel} {input.gaf} > {output.csv}
        """


rule get_bpc_mgc:
    input:
        novel=pjoin(
            WD, "n{n}", "cov{cov}", "mgcactus", "pangenome-mgcactus.gfa.novel.txt"
        ),
        gaf=pjoin(WD, "n{n}", "truecontigs-aln", "mgcactus.cov{cov}.{size}.gaf"),
    output:
        csv=pjoin(WD, "n{n}", "tables-bpc", "mgc.cov{cov}.{size}.csv"),
    threads: workflow.cores / 4
    shell:
        """
        python3 ./utils/novelbases_per_contig.py --tool mgcactus -n {wildcards.n} -c {wildcards.cov} -l {wildcards.size} {input.novel} {input.gaf} >{output.csv}
        """


rule get_bpc_mgcreal:
    input:
        novel=pjoin(WD, "n{n}", "mgcactus", "pangenome-mgcactus-real.gfa.novel.txt"),
        gaf=pjoin(WD, "n{n}", "truecontigs-aln", "mgcactus-real.{size}.gaf"),
    output:
        csv=pjoin(WD, "n{n}", "tables-bpc", "mgc-real.{size}.csv"),
    threads: workflow.cores / 4
    params:
        cov=",".join([str(x) for x in coverages]),
    shell:
        """
        python3 ./utils/novelbases_per_contig.py --tool mgcactus-real -n {wildcards.n} -c {params.cov} -l {wildcards.size} {input.novel} {input.gaf} >{output.csv}
        """


rule get_bpc_palss:
    input:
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
    output:
        csv=pjoin(
            WD,
            "n{n}",
            "tables-bpc",
            "palss-{graph}.d{d}.w{w}.cov{cov}.{size}.csv",
        ),
    threads: workflow.cores / 4
    shell:
        """
        python3 ./utils/novelbases_per_contig.py --tool palss-d{wildcards.d}-w{wildcards.w} -n {wildcards.n} -c {wildcards.cov} -l {wildcards.size} {input.novel} {input.gaf} >{output.csv}
        """
