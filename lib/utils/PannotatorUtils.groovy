import groovy.json.JsonSlurper

class PannotatorUtils {
    public static String get_bakta_db_type(String bakta_db) {
        def version_json_path = new File(bakta_db, "version.json")

        if (!version_json_path.exists()) {
            return null
        }

        try {
            def version_json = new JsonSlurper().parse(version_json_path)
            return version_json?.type as String
        } catch (Exception e) {
            return null
        }
    }

    /**
     * Bash array declarations pairing every assembly of a batch with its sample ID:
     * `sample_ids=(...)` and `asm_files=(...)`, index-aligned.
     *
     * Per-genome processes must use these IDs rather than re-deriving them from file names:
     * with --manifest the ID column can differ from the file name, and downstream steps
     * (manage_pkls.py, Bakpack) look files up by sample ID.
     *
     * @param sampleIds  meta.asm_ids, in batch order
     * @param assemblies the process's staged assembly input (a single path or a list, same order)
     */
    public static String sampleArrays(List sampleIds, Object assemblies) {
        def files = [assemblies].flatten()
        if (files.size() != sampleIds.size()) {
            throw new IllegalArgumentException(
                "Batch has ${sampleIds.size()} sample IDs but ${files.size()} assemblies"
            )
        }
        def ids = sampleIds.collect { shellQuote(it) }.join(' ')
        def names = files.collect { shellQuote(it.fileName) }.join(' ')
        return "sample_ids=(${ids})\nasm_files=(${names})"
    }

    private static String shellQuote(Object value) {
        return "'" + value.toString().replace("'", "'\\''") + "'"
    }
}
