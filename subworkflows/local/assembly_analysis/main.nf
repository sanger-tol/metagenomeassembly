include { CMSEARCH_TO_GFF                 } from '../../../modules/local/cmsearch_to_gff'
include { GENOMAD_ENDTOEND                } from '../../../modules/nf-core/genomad/endtoend'
include { GFASTATS                        } from '../../../modules/nf-core/gfastats'
include { INFERNAL_CMSEARCH               } from '../../../modules/nf-core/infernal/cmsearch'
include { TRNASCANSE                      } from '../../../modules/nf-core/trnascanse'
include { TIARA_TIARA                     } from '../../../modules/nf-core/tiara/tiara'
include { SEQKIT_SPLIT2 as CHUNK_ASSEMBLY } from '../../../modules/nf-core/seqkit/split2'

workflow ASSEMBLY_ANALYSIS {
    take:
    ch_assemblies
    ch_genomad_db
    val_enable_genomad
    ch_rfam_rrna_cm

    main:
    //
    // Module: Calculate basic assembly statistics
    //
    GFASTATS(
        ch_assemblies,
        "",
        "",
        "",
        [[], []],
        [[], []],
        [[], []],
        [[], []],
    )

    //
    // Module: Classify assembled contigs with tiara to domain level
    //
    TIARA_TIARA(ch_assemblies)

    //
    // Module: Run Genomad on the assembly
    //
    GENOMAD_ENDTOEND(
        ch_assemblies.filter { val_enable_genomad },
        ch_genomad_db,
    )

    //
    // Module: chunk assemblies for covariance model searching to allow parallelism and speed groupKey
    // searches.
    //
    CHUNK_ASSEMBLY(ch_assemblies.map { meta, asm -> [meta + [single_end: true], asm] })

    ch_chunked_assembly = CHUNK_ASSEMBLY.out.reads.flatMap { meta, chunked_asms ->
        def asm_list = chunked_asms instanceof List ? chunked_asms : [chunked_asms]
        asm_list
            .withIndex()
            .collect { chunk, idx ->
                [meta - meta.subMap("single_end") + [chunk_n: idx], chunk]
            }
    }

    //
    // Module: Predict tRNAs across an assembly chunk.
    //
    TRNASCANSE(
        ch_chunked_assembly,
        true,
        false,
        true,
        false,
    )

    //
    // Module: Identify rRNA genes in the assembly using Infernal
    //
    ch_infernal_input = ch_chunked_assembly
        .combine(ch_rfam_rrna_cm)
        .map { meta, assembly, cm -> [meta, cm, assembly] }

    INFERNAL_CMSEARCH(
        ch_infernal_input,
        false,
        true,
    )

    //
    // Module: Convert the infernal cmsearch output to gff
    //
    CMSEARCH_TO_GFF(INFERNAL_CMSEARCH.out.target_summary.combine(ch_rfam_rrna_cm))

    emit:
    assembly_statistics   = GFASTATS.out.assembly_summary
    tiara_classifications = TIARA_TIARA.out.classifications
    tiara_log             = TIARA_TIARA.out.log
    genomad_results       = GENOMAD_ENDTOEND.out.genomad_results
    trna_tsv              = TRNASCANSE.out.tsv.map { m, f -> [m - m.subMap("chunk_n"), f] }.groupTuple(by: 0)
    trna_gff              = TRNASCANSE.out.gff.map { m, f -> [m - m.subMap("chunk_n"), f] }.groupTuple(by: 0)
    trna_log              = TRNASCANSE.out.log.map { m, f -> [m - m.subMap("chunk_n"), f] }.groupTuple(by: 0)
    trna_stats            = TRNASCANSE.out.stats.map { m, f -> [m - m.subMap("chunk_n"), f] }.groupTuple(by: 0)
    rrna_gff              = CMSEARCH_TO_GFF.out.gff.map { m, f -> [m - m.subMap("chunk_n"), f] }.groupTuple(by: 0)
}
