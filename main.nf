import java.nio.file.Paths;

/*
** Run parameters.
*/
params.p5_revcmp = 'False'
params.samplesheet_json = null
params.illumina_run_dir = null
params.output_dir = null


/*
** 
*/
params.bin_dir = workflow.projectDir + '/bin'
params.recipe = 'std_1'      // barcode 'recipe'. 'std_1' is the default, which is for non-MegaSci. 'std_2' is for MegaSci.


/*
** Default barcode file paths.
*/
params.p7_barcode_file_default = "$workflow.projectDir/data/p7.txt"
params.p5_barcode_file_default = "$workflow.projectDir/data/p5.txt"
params.rt_barcode_file_default = "$workflow.projectDir/data/rt.txt"
params.ligation_barcode_file_default = "$workflow.projectDir/data/ligation.txt"


/*
** Import modules after defining params.* so that
** the parameters are accessible in the modules.
*/
include {run_check_samplesheet} from './modules/run_check_samplesheet.nf'
include { run_bclconvert } from './modules/run_bclconvert.nf'
include { run_rna_rtlig_demux } from './modules/run_rna_rtlig_demux.nf'


/*
** Run pipeline.
*/
workflow {
  check_params()

  def samplesheet_file = channel.value(file(params.samplesheet_json).toString())
  def illumina_run_dir = channel.value(file(params.illumina_run_dir).toString())
  def p7_barcode_file_default = channel.value(params.p7_barcode_file_default)
  def p5_barcode_file_default = channel.value(params.p5_barcode_file_default)
  def rt_barcode_file_default = channel.value(params.rt_barcode_file_default)
  def ligation_barcode_file_default = channel.value(params.ligation_barcode_file_default)

  run_check_samplesheet(samplesheet_file)
  run_check_samplesheet.out.done_flag.set{check_done}
  run_bclconvert(samplesheet_file, illumina_run_dir, p7_barcode_file_default, p5_barcode_file_default, params.p5_revcmp, check_done)
  run_bclconvert.out.flatMap{ make_pairwise_fastq_bclconvert(it) }.set{fastq_pairs}
  run_rna_rtlig_demux(fastq_pairs, samplesheet_file, rt_barcode_file_default, ligation_barcode_file_default)
}


/*
** Make tuples of fastq file pairs. The objects in fastqs_bclconvert
** are Unix paths. In order to substitute R2 for R1, convert to a
** string, replace, and convert to unix path.
*/
def make_pairwise_fastq_bclconvert(fastqs_bclconvert) {
  def fastq_pairs = []
  for(def fastq_path in fastqs_bclconvert) {
    def fastq_string = fastq_path.toString()
    if(fastq_string =~ /.+_R1_[0-9]{3}\.fastq\.gz/) {
      if(fastq_string =~ '/Undetermined_.+') {
        continue
      }
      def fastq_r1 = fastq_path
      // def fastq_r2 = Paths.get(fastq_string.replaceAll("_R1_", "_R2_"))
      def fastq_r2 = fastq_path.resolveSibling(fastq_path.name.replaceFirst(/_R1_(\d{3})\.fastq\.gz$/, '_R2_$1.fastq.gz'))
      def tuple = new Tuple(fastq_r1, fastq_r2) 
      fastq_pairs.add(tuple)
    }
  }
  return(fastq_pairs)
}


def check_params() {
  def errors = []

  if(!params.samplesheet_json) {
    errors << 'params.samplesheet_json is not set'
  }
  else if(!file(params.samplesheet_json).isFile()) {
    errors << "params.samplesheet_json: file not found: ${params.samplesheet_json}"
  }

  if(!params.illumina_run_dir) {
    errors << 'params.illumina_run_dir is not set'
  }
  else if(!file(params.illumina_run_dir).isDirectory()) {
    errors << "params.illumina_run_dir: directory not found: ${params.illumina_run_dir}"
  }
  else if(!file(params.illumina_run_dir).resolve('RunInfo.xml').exists()) {
    errors << "params.illumina_run_dir: no RunInfo.xml in ${params.illumina_run_dir}"
  }

  if(!params.output_dir) {
    errors << 'params.output_dir is not set'
  }
  else if(file(params.output_dir).exists() && !file(params.output_dir).isDirectory()) {
    errors << "params.output_dir exists but is not a directory: ${params.output_dir}"
  }

  if(!(params.recipe in ['std_1', 'std_2'])) {
    errors << "params.recipe must be 'std_1' or 'std_2', not '${params.recipe}'"
  }

  if(!(params.p5_revcmp.toString().toLowerCase() in ['true', 'false'])) {
    errors << "params.p5_revcmp must be True or False, not '${params.p5_revcmp}'"
  }

  if(errors) {
    error("Invalid parameters:\n  " + errors.join('\n  '))
  }
}


