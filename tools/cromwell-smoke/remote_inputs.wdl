version 1.0

# Three tasks that read public gs:// objects directly, as a WARP task does when it passes a bucket
# path as a String: Cromwell does not localize a String, so the tool itself reads the bucket.
#
#   PrintReads      a 5 GB BAM queried through its .bai for one 100 kb region
#   SelectVariants  a bgzipped VCF with its .tbi
#   IntervalListTools  a Picard tool, whose INPUT is a PicardHtsPath that GATK reads through NIO
#
# run.sh runs this workflow twice under Cromwell's local backend, once with the port's image and
# once with GATK 4.7.0.0's, and compares the outputs' decompressed content.

workflow RemoteInputs {
  input {
    String docker
    # `gatk`; run.sh passes `gatk-rs` for the port's image (`gatk` there is opt-in, GATK_ALIAS=1)
    # and `python3 /opt/gatk/gatk` for the oracle image's wrapper.
    String gatk = "gatk"
    # GATK runs Picard tools as `gatk <Tool>`; the port's image has each as its own binary.
    String picard = "gatk"
    String bam = "gs://gatk-test-data/wgs_bam/NA12878_24RG_hg38/NA12878_24RG_small.hg38.bam"
    String vcf = "gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.known_indels.vcf.gz"
    String interval = "chr20:10000000-10100000"
    String interval_list = "gs://gcp-public-data--broad-references/hg38/v0/wgs_calling_regions.hg38.interval_list"
  }

  call PrintReads { input: docker = docker, gatk = gatk, bam = bam, interval = interval }
  call SelectVariants { input: docker = docker, gatk = gatk, vcf = vcf, interval = interval }
  call IntervalListTools { input: docker = docker, picard = picard, interval_list = interval_list }

  output {
    File reads = PrintReads.out
    File variants = SelectVariants.out
    File intervals = IntervalListTools.out
  }
}

task PrintReads {
  input {
    String docker
    String gatk
    String bam
    String interval
  }
  command <<<
    set -euo pipefail
    ~{gatk} PrintReads -I ~{bam} -L ~{interval} -O reads.bam
  >>>
  runtime { docker: docker }
  output { File out = "reads.bam" }
}

task SelectVariants {
  input {
    String docker
    String gatk
    String vcf
    String interval
  }
  command <<<
    set -euo pipefail
    ~{gatk} SelectVariants -V ~{vcf} -L ~{interval} -O variants.vcf.gz
  >>>
  runtime { docker: docker }
  output { File out = "variants.vcf.gz" }
}

task IntervalListTools {
  input {
    String docker
    String picard
    String interval_list
  }
  command <<<
    set -euo pipefail
    ~{picard} IntervalListTools --INPUT ~{interval_list} --UNIQUE true --OUTPUT unique.interval_list
  >>>
  runtime { docker: docker }
  output { File out = "unique.interval_list" }
}
