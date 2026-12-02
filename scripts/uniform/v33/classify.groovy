// The approved classifier reads one channel, PDPN. The input OME contains that
// exact native plane after the 3x3 median, at the archived classifier calibration.
import qupath.lib.images.ImageData
import qupath.lib.images.servers.ImageServers
import qupath.lib.io.PathIO
import qupath.lib.objects.PathObjects
import qupath.lib.objects.classes.PathClass
import qupath.lib.regions.ImagePlane
import qupath.lib.roi.GeometryTools
import qupath.opencv.ml.pixel.PixelClassifierTools
import qupath.opencv.ml.pixel.PixelClassifiers

def dir = new File(args[0])
def method = new File(args[1])
def input = new File(args[2])
def server = ImageServers.buildServer(new File(dir, 'filtered.ome.tif').toURI(), '--classname', 'qupath.lib.images.servers.bioformats.BioFormatsServerBuilder')
try {
    assert server.nChannels() == 1 && server.getChannel(0).name == 'PDPN'
    assert Math.abs(server.pixelCalibration.averagedPixelSizeMicrons - 0.3774) < 1e-9
    def data = new ImageData(server, ImageData.ImageType.FLUORESCENCE)
    def outlines = PathIO.readObjects(new File(input, 'tissue.geojson').toPath()).findAll { it.pathClass?.toString() == 'Tissue' }
    def region = GeometryTools.union(outlines.collect { it.ROI.geometry })
    assert !region.isEmpty() && region.isValid()
    def tissue = PathObjects.createAnnotationObject(GeometryTools.geometryToROI(region,ImagePlane.getDefaultPlane()), PathClass.fromString('Tissue'))
    data.hierarchy.addObject(tissue)
    data.hierarchy.selectionModel.setSelectedObject(tissue)
    def classifier = PixelClassifiers.readClassifier(new File(method, 'Lymphatics.json').toPath())
    assert PixelClassifierTools.createAnnotationsFromPixelClassifier(data, classifier, 4d, -1d, PixelClassifierTools.CreateObjectOptions.SPLIT)
    def objects = data.hierarchy.annotationObjects.findAll { it.pathClass?.toString() == 'Lymphatic' }.collect {
        def g = it.ROI.geometry.intersection(region)
        g.isEmpty() ? null : PathObjects.createAnnotationObject(GeometryTools.geometryToROI(g,it.ROI.imagePlane), it.pathClass)
    }.findAll { it != null }
    exportObjectsToGeoJson(objects, new File(dir,'classified.geojson').path, 'FEATURE_COLLECTION')
} finally { server.close() }
