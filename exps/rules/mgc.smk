"""
  * pangenome: pjoin(WD, "n{n}", "pangenome-{graph}.gbz")
  * reads: pjoin(WD, sample + "-cov{cov}.fq.gz"),
"""


rule hifiasm:
    input:
        fq=pjoin(WD, sample + "-cov{cov}.fq.gz"),
    output:
        fa1=pjoin(WD, "mgcactus", "cov{cov}", sample + ".asm.bp.hap1.p_ctg.fa"),
        fa2=pjoin(WD, "mgcactus", "cov{cov}", sample + ".asm.bp.hap2.p_ctg.fa"),
        # bed1=pjoin(WD, "mgcactus", "cov{cov}", sample + ".asm.bp.hap1.p_ctg.lowQ.bed"),
        # bed2=pjoin(WD, "mgcactus", "cov{cov}", sample + ".asm.bp.hap2.p_ctg.lowQ.bed"),
        fa=pjoin(WD, "mgcactus", "cov{cov}", sample + ".asm.bp.haps.p_ctg.fa"),
        hfa=pjoin(WD, "mgcactus", "cov{cov}", sample + ".asm.bp.p_ctg.fa"),
        # hbed=pjoin(WD, "mgcactus", "cov{cov}", sample + ".asm.bp.p_ctg.lowQ.bed"),
    params:
        prefix=pjoin(WD, "mgcactus", "cov{cov}", sample + ".asm"),
    threads: workflow.cores
    conda:
        "../envs/hifiasm.yaml"
    log:
        time=pjoin(WD, "logs", "mgcactus", "hifiasm-cov{cov}.time"),
    shell:
        """
        /usr/bin/time -vo {log.time} hifiasm -o {params.prefix} -t{threads} {input.fq}
        awk '/^S/{{print ">"$2;print $3}}' {params.prefix}.bp.hap1.p_ctg.gfa > {output.fa1}
        awk '/^S/{{print ">"$2;print $3}}' {params.prefix}.bp.hap2.p_ctg.gfa > {output.fa2}
        cat {output.fa1} {output.fa2} > {output.fa}
        awk '/^S/{{print ">"$2;print $3}}' {params.prefix}.bp.p_ctg.gfa > {output.hfa}
        """


# rule align_mgc_contigs:
#     input:
#         fa=FA,
#         faq=pjoin(WD, "cov{cov}",sample + ".asm.bp.hap{h}.p_ctg.fa"),
#     output:
#         bam=pjoin(WD,"cov{cov}", sample + ".asm.bp.hap{h}.p_ctg.bam"),
#     conda:
#         "../envs/minimap2.yaml"
#     threads: workflow.cores
#     shell:
#         """
#         minimap2 -t{threads} --MD -ax asm5 --eqx {input.fa} {input.faq} | samtools view -bS | samtools sort > {output.bam}
#         samtools index {output.bam}
#         """


# rule install_minigraphcactus:
#     output:
#         pjoin(WD, "mgc-src", "cactus_env", "bin", "activate"),
#     params:
#         d=pjoin(WD, "mgc-src"),
#     # conda:
#     #     "../envs/mgc.yaml"
#     shell:
#         """
#         rm -rf {params.d}
#         git clone --recursive https://github.com/ComparativeGenomicsToolkit/cactus.git {params.d}
#         cd {params.d}
#         git checkout v3.1.4
#         virtualenv -p python3 cactus_env
#         echo "export PATH=$(pwd)/bin:\$PATH" >> cactus_env/bin/activate
#         echo "export PYTHONPATH=$(pwd)/lib:\$PYTHONPATH" >> cactus_env/bin/activate
#         set +u; source cactus_env/bin/activate; set -u
#         python3 -m pip install -U setuptools pip wheel
#         python3 -m pip install -U .
#         python3 -m pip install -U -r ./toil-requirement.txt
#         sed -i "s/base_singularity_call += \['-u', /base_singularity_call += \[/g" {params.d}/cactus_env/lib/python3.12/site-packages/cactus/shared/common.py
#         """


rule minigraphcactus:
    input:
        ref=FA,
        gbz=pjoin(WD, "n{n}", "pangenome-oneout.gbz"),  # we take known contigs from the pangenome
        fa1=rules.hifiasm.output.fa1,
        fa2=rules.hifiasm.output.fa2,
        venv=cactus_activate,
    output:
        gfa=pjoin(WD, "n{n}", "cov{cov}", "mgcactus", "pangenome-mgcactus.gfa"),
        # ugfa=pjoin(WD, "n{n}", "cov{cov}", "mgcactus", "pangenome-mgcactus.unchop.gfa"),
    params:
        prefix=pjoin(TMP_DIR, WD[1:], "n{n}", "cov{cov}", "mgcactus"),
    threads: workflow.cores
    # conda:
    #     "../envs/mgc.yaml"
    log:
        time=pjoin(WD, "logs", "mgcactus", "full-cov{cov}.n{n}.time"),
        time2=pjoin(WD, "logs", "mgcactus", "mgc-cov{cov}.n{n}.time"),
    shell:
        """
        set +u; source {input.venv}; set -u
        /usr/bin/time -vo {log.time} bash ./utils/run_mgcactus.sh {input.ref} {input.gbz} {sample} {input.fa1} {input.fa2} {params.prefix} {threads} {log.time2} > {output.gfa}
        """


# vg mod --unchop {output.gfa} > {output.ugfa}


rule fix_real_haplotypes:
    input:
        fa1=pjoin(WD, sample + "-hap1.fa"),
        fa2=pjoin(WD, sample + "-hap2.fa"),
    output:
        fa1=pjoin(WD, sample + "-hap1.fixed.fa"),
        fa2=pjoin(WD, sample + "-hap2.fixed.fa"),
    shell:
        """
        sed "s/#/_/g" {input.fa1} > {output.fa1}
        samtools faidx {input.fa1}
        sed "s/#/_/g" {input.fa2} > {output.fa2}
        samtools faidx {output.fa2}
        """


rule minigraphcactus_real:
    input:
        ref=FA,
        gbz=pjoin(WD, "n{n}", "pangenome-oneout.gbz"),  # we take known contigs from the pangenome
        fa1=pjoin(WD, sample + "-hap1.fixed.fa"),
        fa2=pjoin(WD, sample + "-hap2.fixed.fa"),
        venv=cactus_activate,
    output:
        gfa=pjoin(WD, "n{n}", "mgcactus", "pangenome-mgcactus-real.gfa"),
        # ugfa=pjoin(
        #     WD, "n{n}", "mgcactus-real", "pangenome-mgcactus.unchop.gfa"
        # ),
    params:
        prefix=pjoin(TMP_DIR, WD[1:], "n{n}", "mgcactus-real"),
    threads: workflow.cores
    # conda:
    #     "../envs/mgc.yaml"
    log:
        time=pjoin(WD, "logs", "mgcactus-real", "full-real.n{n}.time"),
        time2=pjoin(WD, "logs", "mgcactus-real", "mgc-real.n{n}.time"),
    shell:
        """
        set +u; source {input.venv}; set -u
        /usr/bin/time -vo {log.time} bash ./utils/run_mgcactus.sh {input.ref} {input.gbz} {sample} {input.fa1} {input.fa2} {params.prefix} {threads} {log.time2} > {output.gfa}
        """


# vg mod --unchop {output.gfa} > {output.ugfa}


rule minigraphcactus_haploid:
    input:
        ref=FA,
        gbz=pjoin(WD, "n{n}", "pangenome-oneout.gbz"),  # we take known contigs from the pangenome
        fa=rules.hifiasm.output.hfa,
        venv=cactus_activate,
    output:
        gfa=pjoin(WD, "n{n}", "cov{cov}", "mgcactus", "pangenome-mgcactus-haploid.gfa"),
        # ugfa=pjoin(WD, "n{n}", "cov{cov}", "mgcactus", "pangenome-mgcactus.unchop.gfa"),
    params:
        prefix=pjoin(TMP_DIR, WD[1:], "n{n}", "cov{cov}", "mgcactus-haploid"),
    threads: workflow.cores
    # conda:
    #     "../envs/mgc.yaml"
    log:
        time=pjoin(WD, "logs", "mgcactus-haploid", "full-cov{cov}.n{n}.time"),
        time2=pjoin(WD, "logs", "mgcactus-haploid", "mgc-cov{cov}.n{n}.time"),
    shell:
        """
        set +u; source {input.venv}; set -u
        /usr/bin/time -vo {log.time} bash ./utils/run_mgcactus.haploid.sh {input.ref} {input.gbz} {sample} {input.fa} {params.prefix} {threads} {log.time2} > {output.gfa}
        """
