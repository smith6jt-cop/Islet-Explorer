// Exercise QuPath's overlay painter on exactly the images and image regions
// supplied to the viewer, independently from the PNG-generating process.
import java.awt.image.BufferedImage
import javax.imageio.ImageIO
import qupath.lib.gui.viewer.OverlayOptions
import qupath.lib.gui.viewer.overlays.BufferedImageOverlay
import qupath.lib.regions.ImageRegion
import qupath.lib.io.GsonTools

def root = new File(args[0])
def json = GsonTools.getInstance()
def scripts = new File(root,'scripts').listFiles().findAll { it.name.endsWith('.groovy') }
scripts.each { new GroovyShell(this.class.classLoader).parse(it) }
def options = new OverlayOptions()
options.setShowPixelClassification(true)
def results = [:]
def modes = ['priority','finalnerve','finalcollagen','old','classified','approved','final','old31','final31','add31','old34','final34','add34']
new File(root,'review/comparisons').listFiles().findAll { it.isDirectory() }.each { folder ->
    def rows = json.fromJson(new File(folder,'fields.json').text,List)
    int tested = 0
    rows.each { f ->
        def region = ImageRegion.createInstance(f.x as int,f.y as int,f.width as int,f.height as int,0,0)
        modes.each { mode ->
            def source = ImageIO.read(new File(folder,f.tile+'/'+mode+'.png'))
            assert source.width == region.width && source.height == region.height && source.colorModel.hasAlpha()
            if (f.tile in ['0','1'] || (folder.name in ['Aab_6450','Aab_6505','ND_6356'] && (f.tile as int)<11)) {
                def overlay = new BufferedImageOverlay(options,region,source)
                def canvas = new BufferedImage(region.width,region.height,BufferedImage.TYPE_INT_ARGB)
                def g = canvas.createGraphics()
                try {
                    g.translate(-region.x,-region.y)
                    overlay.paintOverlay(g,region,1d,null,true)
                } finally { g.dispose() }
                assert Arrays.equals(canvas.getRGB(0,0,canvas.width,canvas.height,null,0,canvas.width),
                                     source.getRGB(0,0,source.width,source.height,null,0,source.width)) : folder.name+' '+mode
                tested++
            }
        }
    }
    results[folder.name] = [registered_fields:rows.size(),layers:modes.size(),painted_layers:tested]
    if (folder.name=='ND_6232') {
        def submitted = new File(folder,'submitted/comparisons')
        def fields = json.fromJson(new File(submitted,'fields.json').text,List)
        int checks=0
        fields.each { f ->
            def region=ImageRegion.createInstance(f.x as int,f.y as int,f.width as int,f.height as int,0,0)
            ['before_extension','before_normalization','normalized','final','added','removed','competition','priority'].each { mode ->
                def img=ImageIO.read(new File(submitted,f.tile+'/'+mode+'.png'))
                assert img.width==region.width && img.height==region.height
                def overlay=new BufferedImageOverlay(options,region,img)
                def canvas=new BufferedImage(img.width,img.height,BufferedImage.TYPE_INT_ARGB)
                def g=canvas.createGraphics()
                try {
                    g.translate(-region.x,-region.y)
                    overlay.paintOverlay(g,region,1d,null,true)
                } finally {g.dispose()}
                assert Arrays.equals(img.alphaRaster.getSamples(0,0,img.width,img.height,0,(int[])null),
                        canvas.alphaRaster.getSamples(0,0,img.width,img.height,0,(int[])null))
                checks++
            }
        }
        assert checks==fields.size()*8 && fields.any { it.name=='Overview central structure' }
        results[folder.name].submitted_field_layers=checks
    }
}
assert results.size()==20
new File(root,'review/overlay_checks.json').text=GsonTools.getInstance(true).toJson(results)+'\n'
println 'Verified registered comparison tiles for '+results.size()+' donors'
