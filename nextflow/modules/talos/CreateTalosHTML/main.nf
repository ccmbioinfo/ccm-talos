process CreateTalosHTML {
    tag "${cohort}"
    container params.container
    publishDir { report_dir }, mode: 'copy'

    input:
        tuple val(cohort), path(talos_result_json), path(panelapp_data), path(talos_config), path(ext_ids), path(seqr_ids), path(cohort_map), val(report_dir)
        val timestamp

    output:
        tuple val(cohort), path("${cohort}_report_${timestamp}.html"), emit: report
        tuple val(cohort), path("${cohort}_report_${timestamp}_*.html"), optional: true, emit: sub_reports

    // ext_ids, seqr_ids and cohort_map are optional - absent inputs arrive as [] (falsy, stages nothing)
    script:
        def ext_id_arg = ext_ids ? "--ext_ids $ext_ids" : ''
        def seqr_arg = seqr_ids ? "--seqr_ids $seqr_ids" : ''
        def cohort_map_arg = cohort_map ? "--cohort_map $cohort_map" : ''

        """
        set -euo pipefail

        export TALOS_CONFIG=${talos_config}
        python -m talos.create_talos_html \
            --input ${talos_result_json} \
            --panelapp ${panelapp_data} \
            --output ${cohort}_report_${timestamp}.html $ext_id_arg $seqr_arg $cohort_map_arg
        """
}
