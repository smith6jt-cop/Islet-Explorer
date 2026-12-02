// Load and check every new layer before replacing structure annotations.
// The WKB is traced at native pixel edges using four-connectivity.
import qupath.lib.io.GsonTools
import qupath.lib.objects.PathObjects
import qupath.lib.objects.classes.PathClass
import qupath.lib.regions.ImagePlane
import qupath.lib.roi.GeometryTools
import org.locationtech.jts.io.WKBReader
import java.awt.Color
import java.awt.image.BufferedImage
import java.security.MessageDigest

return { hierarchy, File results, boolean checkSources ->
    def metrics = GsonTools.getInstance().fromJson(new File(results,'metrics.json').text,Map)
    def targets = [nerve:'Nerve',cd31:'Capillary',cd34:'CD34 sensitive',pdpn:'Lymphatic',collagen:'Collagen IV']
    def sourceNames = targets + [pdpn:'Lymphatic revised']
    def obsolete = targets.values().toSet() + ['Lymphatic sensitive','Lymphatic revised']
    def oldLayers = hierarchy.annotationObjects.groupBy { it.pathClass?.toString() }
    int width = metrics.native_shape[1], height = metrics.native_shape[0]
    def hashLayer = { objects ->
        def image = new BufferedImage(width,height,BufferedImage.TYPE_BYTE_GRAY)
        def pen = image.createGraphics()
        try {
            pen.color = Color.WHITE
            objects.each { pen.fill(it.ROI.shape) }
        } finally { pen.dispose() }
        MessageDigest.getInstance('SHA-256').digest(image.raster.dataBuffer.data).encodeHex().toString()
    }
    def reader = new WKBReader(GeometryTools.getDefaultFactory())
    def layers = [:]
    targets.each { key, name ->
        def row = metrics.layers[key]
        if (checkSources && hashLayer(oldLayers[sourceNames[key]]) != row.prior_sha256)
            throw new IOException('The source outlines have changed for '+name)
        def objects = []
        long area = 0
        def cls = PathClass.getInstance(name)
        new DataInputStream(new BufferedInputStream(new FileInputStream(new File(results,key+'.wkb')))).withCloseable { input ->
            int n = input.readInt()
            for (int i=0; i<n; i++) {
                def geom = reader.read(input.readNBytes(input.readInt()))
                def roi = GeometryTools.geometryToROI(geom,ImagePlane.getDefaultPlane())
                area += Math.round(roi.getArea())
                objects << PathObjects.createAnnotationObject(roi,cls)
            }
            assert input.read()==-1
        }
        if (area != row.pixels || hashLayer(objects) != row.sha256)
            throw new IOException('Native object outline verification failed for '+name)
        layers[name] = objects
    }
    def previous = oldLayers.findAll { name, objects -> obsolete.contains(name) }.values().flatten()
    hierarchy.removeObjects(previous,true)
    layers.values().each { hierarchy.rootObject.addChildObjects(it) }
    hierarchy.fireHierarchyChangedEvent(this)
    [counts:layers.collectEntries { k,v -> [(k):v.size()] }, hashLayer:hashLayer]
}
