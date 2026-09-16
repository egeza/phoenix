/*
========================================================================================
    UPDATE_SEROTYPING
========================================================================================
    Runs ECTyper (Escherichia), SISTR (Salmonella), and Kleborate (Klebsiella) for
    -entry UPDATE_PHOENIX.

    This logic was moved out of workflows/update_phoenix.nf verbatim (no behavior
    change) because that workflow's single UPDATE_PHOENIX_WF block was tripping
    Nextflow/Groovy's hard 65535-Unicode-code-unit limit on a single compiled
    string once Kleborate was added ("String too long" compile error). Splitting
    this self-contained chunk into its own subworkflow file gives that limit
    plenty of headroom again.
========================================================================================
*/

include { ECTYPER    } from '../../modules/local/ectyper'
include { SISTR      } from '../../modules/local/sistr'
include { KLEBORATE  } from '../../modules/local/kleborate'

def get_taxa(input_ch){
        def genus = ""
        def species = ""
        input_ch[1].eachLine { line ->
            if (line.startsWith("G:")) {
                def parts = line.split(":")[1].trim().split('\t')
                genus = parts.size() > 1 ? parts[1] : parts[0]
            } else if (line.startsWith("s:")) {
                def parts = line.split(":")[1].trim().split('\t')
                species = parts.size() > 1 ? parts[1] : parts[0]
            }
        }
        //return ["$genus $species", input_ch[0], input_ch[1]]
        return ["$genus", input_ch[0], input_ch[1]]
}

workflow UPDATE_SEROTYPING {
    take:
        tax_file_ch              // CHECK_SHIGAPASS_TAXA.out.tax_file.concat(CREATE_INPUT_CHANNELS.out.taxonomy)
        scaffolds_for_update_ch
        fairy_outcome_ch         // CREATE_INPUT_CHANNELS.out.fairy_outcome
        isolates_needing_update

    main:
        ch_versions = Channel.empty()

        ////////////////////////////////////// ECTYPER //////////////////////////////////////
        // Run ECTyper on Escherichia samples (post-ShigaPass taxa correction; not Shigella).
        // create_input_channels does not emit existing ectyper results, so run for all
        // Escherichia isolates that need updating and passed fairy.
        ectyper_ch = tax_file_ch
            .unique{ meta, file -> [meta.id, meta.project_id] }
            .combine(isolates_needing_update)
            .filter{ meta, tax_file, update_ids -> update_ids.contains(meta.id) }
            .map{    meta, tax_file, update_ids -> [meta, tax_file] }
            .map{ it -> get_taxa(it) }
            .filter{ taxa, meta, taxonomy -> taxa.contains("Escherichia") }
            .map{ taxa, meta, taxonomy -> [[id:meta.id, project_id:meta.project_id], taxonomy] }
            .join(scaffolds_for_update_ch.map{ meta, filtered_scaffolds -> [[id:meta.id, project_id:meta.project_id], filtered_scaffolds]}, by: [[0][0],[0][1]])
            .join(fairy_outcome_ch.map{ meta, fairy_outcome ->
                def content = file(fairy_outcome.toString()).text
                def passed = !content.contains("FAILED")
                [[id:meta.id, project_id:meta.project_id], [fairy_outcome, passed]]}, by: [[0][0],[0][1]])
            .filter{ meta, taxonomy, filtered_scaffolds, fairy_data -> fairy_data[1] == true }
            .map{    meta, taxonomy, filtered_scaffolds, fairy_data -> [meta, filtered_scaffolds] }

        ECTYPER (
            ectyper_ch
        )
        ch_versions = ch_versions.mix(ECTYPER.out.versions)

        ////////////////////////////////////// SISTR //////////////////////////////////////
        // Run SISTR on Salmonella samples (O/H antigen + serovar prediction).
        // create_input_channels does not emit existing sistr results, so run for all
        // Salmonella isolates that need updating and passed fairy.
        sistr_ch = tax_file_ch
            .unique{ meta, file -> [meta.id, meta.project_id] }
            .combine(isolates_needing_update)
            .filter{ meta, tax_file, update_ids -> update_ids.contains(meta.id) }
            .map{    meta, tax_file, update_ids -> [meta, tax_file] }
            .map{ it -> get_taxa(it) }
            .filter{ taxa, meta, taxonomy -> taxa.contains("Salmonella") }
            .map{ taxa, meta, taxonomy -> [[id:meta.id, project_id:meta.project_id], taxonomy] }
            .join(scaffolds_for_update_ch.map{ meta, filtered_scaffolds -> [[id:meta.id, project_id:meta.project_id], filtered_scaffolds]}, by: [[0][0],[0][1]])
            .join(fairy_outcome_ch.map{ meta, fairy_outcome ->
                def content = file(fairy_outcome.toString()).text
                def passed = !content.contains("FAILED")
                [[id:meta.id, project_id:meta.project_id], [fairy_outcome, passed]]}, by: [[0][0],[0][1]])
            .filter{ meta, taxonomy, filtered_scaffolds, fairy_data -> fairy_data[1] == true }
            .map{    meta, taxonomy, filtered_scaffolds, fairy_data -> [meta, filtered_scaffolds] }

        SISTR (
            sistr_ch
        )
        ch_versions = ch_versions.mix(SISTR.out.versions)

        ////////////////////////////////////// KLEBORATE //////////////////////////////////////
        // Run Kleborate on Klebsiella samples (KPSC profile; -p kpsc covers K. pneumoniae SC).
        // create_input_channels does not emit existing kleborate results, so run for all
        // Klebsiella isolates that need updating and passed fairy.
        kleborate_ch = tax_file_ch
            .unique{ meta, file -> [meta.id, meta.project_id] }
            .combine(isolates_needing_update)
            .filter{ meta, tax_file, update_ids -> update_ids.contains(meta.id) }
            .map{    meta, tax_file, update_ids -> [meta, tax_file] }
            .map{ it -> get_taxa(it) }
            .filter{ taxa, meta, taxonomy -> taxa.contains("Klebsiella") }
            .map{ taxa, meta, taxonomy -> [[id:meta.id, project_id:meta.project_id], taxonomy] }
            .join(scaffolds_for_update_ch.map{ meta, filtered_scaffolds -> [[id:meta.id, project_id:meta.project_id], filtered_scaffolds]}, by: [[0][0],[0][1]])
            .join(fairy_outcome_ch.map{ meta, fairy_outcome ->
                def content = file(fairy_outcome.toString()).text
                def passed = !content.contains("FAILED")
                [[id:meta.id, project_id:meta.project_id], [fairy_outcome, passed]]}, by: [[0][0],[0][1]])
            .filter{ meta, taxonomy, filtered_scaffolds, fairy_data -> fairy_data[1] == true }
            .map{    meta, taxonomy, filtered_scaffolds, fairy_data -> [meta, filtered_scaffolds] }

        KLEBORATE (
            kleborate_ch
        )
        ch_versions = ch_versions.mix(KLEBORATE.out.versions)

    emit:
        ectyper_tsv      = ECTYPER.out.tsv
        sistr_tsv        = SISTR.out.tsv
        kleborate_report = KLEBORATE.out.report
        versions         = ch_versions
}
