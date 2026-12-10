// MultiQC: combines the reports from many samples into one HTML report.
// It runs once for the whole experiment (not once per sample).
// Used with an alias in main.nf so it can run again after trimming.

process MULTIQC {

    input:
    path(report_files)    // all the files to summarise, gathered into one list
    val(report_name)      // name for the report, e.g. 'multiqc_pre_trim'

    output:
    path("${report_name}.html"), emit: report
    path("${report_name}_data"), emit: data

    script:
    // 'multiqc .' searches the current folder for reports it recognises.
    // '-n' sets the report name; the data folder is named <name>_data.
    """
    multiqc . -n ${report_name}
    """
}
