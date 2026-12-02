// QuPath script arguments are the saved project.qpproj and a new output TSV.
import qupath.lib.projects.ProjectIO
import java.awt.image.BufferedImage
import java.nio.file.Files

if (args.length != 2) throw new IllegalArgumentException('Expected project.qpproj and output TSV')
def project = ProjectIO.loadProject(new File(args[0]), BufferedImage.class)
def target = new File(args[1]).absoluteFile.toPath()
def temporary = Files.createTempFile(target.parent, 'reviewed-cores-', '.tsv')
def classes = ['Islet', 'EndocrineCluster', 'EndocrineSingle'] as Set
try {
    temporary.toFile().withWriter('UTF-8') { out ->
        out.println('image\tobject_id\told_class\told_name\tcore_area_um2')
        project.imageList.each { entry ->
            def data = entry.readImageData()
            try {
                def calibration = data.server.pixelCalibration
                if (!calibration.hasPixelSizeMicrons())
                    throw new IOException("Missing calibration for ${entry.imageName}")
                def width = calibration.pixelWidthMicrons
                def height = calibration.pixelHeightMicrons
                if (![width, height].every { Double.isFinite(it) && it > 0 })
                    throw new IOException("Invalid calibration for ${entry.imageName}")
                data.hierarchy.annotationObjects.each { object ->
                    def cls = object.pathClass?.toString()
                    if (classes.contains(cls)) {
                        if (!object.ROI?.isArea()) throw new IOException("Missing outline for ${object.ID}")
                        def area = object.ROI.getScaledArea(width, height)
                        def fields = [entry.imageName, object.ID, cls, object.name, area]
                        if (fields.any { it == null || it.toString() =~ /[\t\r\n]/ })
                            throw new IOException("Unusable annotation fields for ${object.ID}")
                        out.println(fields.join('\t'))
                    }
                }
            } finally {
                data.close()
            }
        }
    }
    Files.move(temporary, target)
} finally {
    Files.deleteIfExists(temporary)
}
