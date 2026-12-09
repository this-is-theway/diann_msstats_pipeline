/*
========================================================================================
    Helper Functions
========================================================================================
    Parameter / input-file checks run by main.nf before any process starts.
----------------------------------------------------------------------------------------
*/

// Early check of the contrast table (comparison_type 'complex') against the
// experimental design, so a wrong condition name fails before the DIA-NN search.
// The R report checks it again against the conditions present in the data.
def splitCsvLine(String line) {
    return line.split(',', -1).collect { it.trim().replaceAll(/^"|"$/, '').trim() }
}

def checkContrastFile(contrast_path, design_path) {
    def rows = file(contrast_path, checkIfExists: true).readLines().findAll { it.trim() }
    if (rows.size() < 2) {
        error "Contrast table ${contrast_path} must have a header and at least one condition row"
    }
    def header      = splitCsvLine(rows[0])
    def comparisons = header.drop(1)
    if (!comparisons || comparisons.any { !it } || comparisons.toSet().size() != comparisons.size()) {
        error "Contrast table ${contrast_path}: the header must be a condition column followed by unique, non-empty comparison names"
    }

    def design = file(design_path, checkIfExists: true).readLines().findAll { it.trim() }
    def exp_idx = splitCsvLine(design[0])*.toLowerCase().indexOf('experiment')
    if (exp_idx < 0) {
        error "Experimental design ${design_path} is missing column 'experiment'"
    }
    def design_conditions = design.drop(1).collect { splitCsvLine(it)[exp_idx] }.findAll { it }.unique()

    def sums = [0.0d] * comparisons.size()
    def table_conditions = []
    rows.drop(1).each { line ->
        def cells     = splitCsvLine(line)
        def condition = cells[0]
        if (!condition) {
            error "Contrast table ${contrast_path}: empty condition name in row '${line}'"
        }
        table_conditions << condition
        comparisons.eachWithIndex { comparison, i ->
            def value = cells.size() > i + 1 ? cells[i + 1] : ''
            if (!value.isDouble()) {
                error "Contrast table ${contrast_path}: weight '${value}' for condition '${condition}' in comparison '${comparison}' is not a number"
            }
            sums[i] += value.toDouble()
        }
    }

    def duplicated = table_conditions.findAll { c -> table_conditions.count(c) > 1 }.unique()
    if (duplicated) {
        error "Contrast table ${contrast_path}: duplicated condition(s): ${duplicated.join(', ')}"
    }
    def unknown = table_conditions - design_conditions
    if (unknown) {
        error "Contrast table ${contrast_path}: condition(s) ${unknown.join(', ')} not found in the 'experiment' column of the experimental design (available: ${design_conditions.join(', ')})"
    }
    comparisons.eachWithIndex { comparison, i ->
        if (Math.abs(sums[i]) > 1e-6) {
            error "Contrast table ${contrast_path}: weights of comparison '${comparison}' sum to ${sums[i]}, they must sum to 0 (e.g. 1, -0.5, -0.5)"
        }
    }
}