import qupath.lib.projects.*
import qupath.lib.io.PathIO
import java.awt.image.BufferedImage
import qupath.lib.images.ImageData
import qupath.lib.io.GsonTools
import qupath.lib.objects.*
import qupath.lib.objects.classes.PathClass
import qupath.lib.roi.interfaces.ROI
import qupath.lib.objects.hierarchy.PathObjectHierarchy
import qupath.lib.regions.RegionRequest
import groovy.transform.CompileStatic
import java.awt.image.BufferedImage
import java.awt.Color
import java.awt.RenderingHints
import java.security.MessageDigest

@CompileStatic
class Integrity {
    static boolean roi(ROI a,ROI b){
        if(a==null || b==null) return a==null && b==null
        return a.getClass()==b.getClass() && a.getImagePlane()==b.getImagePlane() &&
               a.getGeometry().equalsExact(b.getGeometry())
    }
    static String partner(String name) {
        if (name.contains(': HLADR: ')) return name.replace(': HLADR: ', ': PDPN: ')
        if (name.contains(': PDPN: ')) return name.replace(': PDPN: ', ': HLADR: ')
        if (name in ['Typing pos__HLADR','Typing fold__HLADR']) return name.replace('HLADR','PDPN')
        if (name in ['Typing pos__PDPN','Typing fold__PDPN']) return name.replace('PDPN','HLADR')
        return name
    }
    static void correctCell(PathCellObject cell) {
        def m=cell.getMeasurementList()
        for (String key : m.getNames()) {
            if (!key.contains('HLADR')) continue
            String other=partner(key)
            if (other==key) continue
            if (!m.containsKey(other)) throw new IOException("Unpaired cell marker "+key)
            double value=m.get(key)
            m.put(key,m.get(other))
            m.put(other,value)
        }
        m.close()
    }
    static boolean same(PathObject a,PathObject b,boolean corrected){
        if(a==null || a.getClass()!=b.getClass() || a.getPathClass()?.toString()!=b.getPathClass()?.toString() ||
           a.getName()!=b.getName() || a.getColor()!=b.getColor() || a.isLocked()!=b.isLocked() ||
           a.getMetadata()!=b.getMetadata() || !roi(a.getROI(),b.getROI())) return false
        if(a instanceof PathCellObject && !roi(((PathCellObject)a).getNucleusROI(),((PathCellObject)b).getNucleusROI()))return false
        def ap=a.getParent(),bp=b.getParent()
        if(ap.isRootObject()!=bp.isRootObject() || (!ap.isRootObject() && ap.getID()!=bp.getID()))return false
        if(a.hasMeasurements()!=b.hasMeasurements())return false
        if(a.hasMeasurements()){
            def m=a.getMeasurementList(),n=b.getMeasurementList()
            if(m.getNames()!=n.getNames())return false
            if (corrected && a instanceof PathCellObject) {
                for (String key : m.getNames()) {
                    if (Double.compare(m.get(key),n.get(partner(key)))!=0) return false
                }
            } else if(!Arrays.equals(m.values(),n.values())) return false
        }
        return true
    }
    static Map<UUID,PathObject> index(PathObjectHierarchy h){
        Map<UUID,PathObject> map=new HashMap<>()
        for(PathObject o:h.getFlattenedObjectList(null)){
            if(!o.isRootObject() && map.put(o.getID(),o)!=null)throw new IOException("Duplicate UUID "+o.getID())
        }
        return map
    }
}


def (tag, base, project, work) = args
def locate = { path -> ProjectIO.loadProject(new File(path, 'project.qpproj').canonicalFile, BufferedImage.class).imageList.find { it.imageName == tag } }
def updating = args.size() > 4 && args[4] == 'update'
def physical = args.size() > 4 && args[4] == 'physical'
def source = locate(base), dest = locate(project)
def path = source.entryPath.resolve('data.qpdata')
def signature = { -> [java.nio.file.Files.size(path), java.nio.file.Files.getLastModifiedTime(path)] }
def sourceSignature = signature()
def folder = new File(work)
def method = new File(project,'review/method')
def stats = GsonTools.getInstance().fromJson(new File(folder,'metrics.json').text,Map)
def target = [nerve:'Nerve',cd31:'Capillary',cd34:'CD34 sensitive',pdpn:'Lymphatic',collagen:'Collagen IV']
def obsolete = target.values().toSet() + ['Lymphatic sensitive','Lymphatic revised']
def original = source.readImageData()
def keep = Integrity.index(original.hierarchy).findAll {id,o -> !o.isAnnotation() || !obsolete.contains(o.pathClass?.toString())}
def sourceGroups = original.hierarchy.annotationObjects.groupBy { it.pathClass?.toString() }
def data = PathIO.readImageData(source.entryPath.resolve('data.qpdata'), dest.serverBuilder)
if (physical) {
    assert base != project && original.server.metadata.channels*.name[8..9] == ['HLADR','PDPN']
    def calibrated = dest.serverBuilder.build()
    try {
        assert calibrated.metadata.channels*.name[8..9] == ['PDPN','HLADR']
        data.updateServerMetadata(calibrated.metadata)
    } finally { calibrated.close() }
    data.hierarchy.cellObjects.each { Integrity.correctCell(it) }
}
def builder = new GroovyShell(this.class.classLoader).evaluate(new File(method,'native_structure_hierarchy.groovy'))
def result = builder(data.hierarchy,folder,false)
def previous = updating || physical ? GsonTools.getInstance().fromJson(new File(base,'review/'+tag+'.json').text,Map) : null
target.each {key,name ->
    def expectedHash = updating || physical ? previous.layers[key].sha256 : stats.layers[key].prior_sha256
    assert result.hashLayer(sourceGroups[name]) == expectedHash : 'Source structure has changed: '+name
}
if (updating) {
    // Serialize the brief on-disk replacement across donors, while allowing
    // independent verification to proceed concurrently.
    new RandomAccessFile(new File(folder.parentFile,'.save-v33.lock'),'rw').withCloseable { file ->
        def lock = file.channel.lock()
        try {
            if (signature() != sourceSignature) throw new IOException('Donor was edited during rebuild: '+tag)
            dest.saveImageData(data)
        } finally { lock.release() }
    }
} else {
    dest.saveImageData(data)
}
data.close()
def saved = locate(project).readImageData()
try {
    def index = Integrity.index(saved.hierarchy)
    assert index.size() == keep.size() + result.counts.values().sum()
    keep.each {id,o -> assert Integrity.same(o,index[id],physical) : id}
    def groups = saved.hierarchy.annotationObjects.groupBy { it.pathClass?.toString() }
    assert !groups.containsKey('Lymphatic sensitive') && !groups.containsKey('Lymphatic revised')
    target.each {key,name ->
        assert groups[name].size() == stats.layers[key].objects
        assert result.hashLayer(groups[name]) == stats.layers[key].sha256 : name
    }
    def actual = saved.server
    def expected = dest.serverBuilder.build()
    try {
        assert actual.URIs == expected.URIs
        assert actual.metadata.channels*.name == expected.metadata.channels*.name
        def band = actual.metadata.channels*.name.indexOf('PDPN')
        assert band >= 0
        // A raw-channel check against the original acquisition, independently
        // of the classifier and the TIFF-reading implementation.
        def checks = GsonTools.getInstance().fromJson(new File(project,'review/inputs/'+tag+'/channel_checks.json').text,Map)
        checks.regions.each { row ->
            def region = RegionRequest.createInstance(actual.path,1d,row.x as int,row.y as int,row.w as int,row.h as int)
            def raster = actual.readRegion(region).raster
            int[] values = raster.getSamples(0,0,raster.width,raster.height,band,(int[])null)
            long sum = 0
            for (int v : values) sum += v
            assert sum == row.original_sum.longValue() : 'Saved raw PDPN plane differs from acquisition'
        }
        stats['pdpn_band_one_based'] = band+1
    } finally { expected.close() }
    if (physical) {
        def controls = new File(project,'review/inputs/'+tag+'/cell_checks.tsv')
        if (!controls.isFile()) controls = new File(folder,'cell_checks.tsv')
        assert controls.isFile()
        controls.eachLine { line ->
            def fields = line.split('	',-1)
            def cell = index[UUID.fromString(fields[0])]
            assert cell instanceof PathCellObject
            def m=cell.measurementList
            ['Cell: PDPN: Mean','Cell: HLADR: Mean','Typing fold__PDPN','Typing fold__HLADR'].eachWithIndex { name,i ->
                if (fields[i+1] != '') {
                    double reference = Double.parseDouble(fields[i+1]), measured = m.get(name)
                    assert Math.abs(reference-measured) <= Math.max(0.0002, Math.abs(reference)*0.0001) : tag+' '+cell.ID+' '+name+' '+measured+' '+reference
                }
            }
        }
        stats['cell_marker_entries_corrected'] = saved.hierarchy.cellObjects.size()
    }
    stats['objects'] = result.counts
    stats['preserved_objects'] = keep.size()
    stats['detections'] = saved.hierarchy.detectionObjects.size()
    stats['annotations'] = saved.hierarchy.annotationObjects.size()
    stats['saved_masks_equal'] = true
    stats['preserved_inventory_equal'] = true
    new File(project,'review/'+tag+'.json').text = GsonTools.getInstance(true).toJson(stats)+'\n'
    println 'Verified saved v33 '+tag
} finally { saved.close(); original.close() }
