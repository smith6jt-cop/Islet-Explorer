// Run on the open donor. The native builder authenticates the filtered input,
// classified geometry, gated selection, and all five polygon rasters.
import java.nio.file.Files
import qupath.lib.io.GsonTools

def project = getProject()
def entry = getProjectEntry()
if (!entry || !project) throw new IllegalStateException('Open a donor in the v33 project.')
def root = project.path.parent.toFile().canonicalFile
def method = new File(root,'review/method')
def tag = entry.getMetadataValue('Donor')
def config = GsonTools.getInstance().fromJson(new File(method,'runtime.json').text, Map)
def inputs = new File(root,'review/inputs/'+tag)
def slide = new File(entry.serverBuilder.URIs.first())
def work = Files.createTempDirectory('qupath-v33-rerun-').toFile()
try {
    def log = new File(work,'build.log')
    def cmd = [config.python,new File(method,'create_v33.py'),slide,inputs,work]*.toString()
    def builder = new ProcessBuilder(cmd).redirectErrorStream(true).redirectOutput(log)
    builder.environment().put('OPENBLAS_NUM_THREADS','1')
    if (builder.start().waitFor()!=0)
        throw new IOException(log.text.takeRight(3600) + (new File(work,"classifier.log").exists() ? new File(work,"classifier.log").text.takeRight(6000) : ""))
    def json = GsonTools.getInstance()
    def expected = json.fromJson(new File(root,'review/'+tag+'.json').text,Map)
    def fresh = json.fromJson(new File(work,'metrics.json').text,Map)
    def targets = [nerve:'Nerve',cd31:'Capillary',cd34:'CD34 sensitive',pdpn:'Lymphatic',collagen:'Collagen IV']
    targets.each { key,name -> assert fresh.layers[key].sha256 == expected.layers[key].sha256 : name }
    def install = new GroovyShell(this.class.classLoader).evaluate(new File(method,'native_structure_hierarchy.groovy'))
    def result = install(getCurrentHierarchy(),work,false)
    assert result.counts == expected.objects
    if (args?.size() && args[0]=='verify-rerun') {
        def audit = [donor:tag, archive_geometry_equal:fresh.pdpn_stages.archive_geometry_equal,
                     pdpn_stages:fresh.pdpn_stages, mask_sha256:fresh.layers.collectEntries{k,v -> [(k):v.sha256]},objects:result.counts]
        new File(root,'review/rerun_'+tag+'.json').text = GsonTools.getInstance(true).toJson(audit)+'\n'
    }
    println 'Reproduced all five saved masks for '+tag+' '+result.counts
} finally { work.deleteDir() }
