// Reconstruct build-time references directly from the immutable v32 project
// when the original verified native TIFF cache is unavailable.
import java.awt.Color
import java.awt.image.BufferedImage
import javax.imageio.ImageIO
import qupath.lib.projects.ProjectIO

def (project, tag, output) = args
def entry = ProjectIO.loadProject(new File(project,'project.qpproj'),BufferedImage.class).imageList.find { it.imageName==tag }
def data = entry.readImageData()
try {
    def layers = data.hierarchy.annotationObjects.groupBy { it.pathClass?.toString() }
    [nerve:'Nerve',cd31:'Capillary',cd34:'CD34 sensitive',pdpn:'Lymphatic',collagen:'Collagen IV'].each {key, name ->
        def img = new BufferedImage(data.server.width,data.server.height,BufferedImage.TYPE_BYTE_GRAY)
        def g = img.createGraphics()
        try {
            g.color = Color.WHITE
            layers[name].each { g.fill(it.ROI.shape) }
        } finally { g.dispose() }
        assert ImageIO.write(img,'png',new File(output,key+'.png'))
    }
} finally { data.close() }
