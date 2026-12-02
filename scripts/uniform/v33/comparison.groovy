// These image overlays do not enter the object hierarchy. All reviewed fields
// for this donor are registered in native pixels. Switching modes keeps the camera fixed.
import javafx.application.Platform
import javax.imageio.ImageIO
import qupath.fx.dialogs.Dialogs
import qupath.lib.display.DirectServerChannelInfo
import qupath.lib.gui.QuPathGUI
import qupath.lib.gui.viewer.overlays.BufferedImageOverlay
import qupath.lib.regions.ImageRegion
import qupath.lib.io.GsonTools

def gui = QuPathGUI.getInstance()
if (gui?.viewer?.imageData==null || gui.project==null) return
def choose = {
    def viewer = gui.viewer
    def tag = gui.project.getEntry(viewer.imageData).getMetadataValue('Donor')
    def directory = gui.project.path.parent.resolve('review/comparisons/'+tag).toFile()
    def modes = ['PDPN with CD34 priority':['PDPN','priority'], 'B3TUBB nerve outlines':['B3TUBB','finalnerve'], 'Collagen IV outlines':['ColIV','finalcollagen'], 'Raw PDPN':['PDPN',null], 'Raw HLADR':['HLADR',null], 'v32 PDPN outlines':['PDPN','old'],
                 'Filtered classifier before gate':['PDPN','classified'],
                 'Approved filtered and gated PDPN':['PDPN','approved'], 'Final v33 PDPN':['PDPN','final'],
                 'Raw CD31':['CD31',null], 'v32 CD31':['CD31','old31'], 'Final v33 CD31':['CD31','final31'],
                 'CD31 additions only':['CD31','add31'], 'Raw CD34':['CD34',null],
                 'v32 CD34':['CD34','old34'], 'Final v33 CD34':['CD34','final34'],
                 'CD34 additions only':['CD34','add34']]
    def settings = GsonTools.getInstance().fromJson(new File(gui.project.path.parent.toFile(),'review/inputs/'+tag+'/approved.json').text, Map)
    if (settings.baseline_kind == 'physical_acquisition') {
        modes.remove('v32 PDPN outlines')
        modes['v32 outlines on historical HLADR']=['HLADR','old']
    }
    def key = 'islet.v33.fieldOverlay'
    def mode = Dialogs.showChoiceDialog('Compare review outlines','Layer on the same field',modes.keySet().toList(),viewer.view.properties.get('islet.v33.mode') ?: 'Raw PDPN')
    if (!mode) return
    def old = viewer.view.properties.remove(key)
    if (old != null) {
        viewer.imageDataProperty().removeListener(old)
        viewer.customOverlayLayers.remove(old)
    }
    viewer.view.properties.put('islet.v33.mode',mode)
    def (channel,layer) = modes[mode]
    def display = viewer.imageDisplay
    def channels = display.availableChannels().findAll { it instanceof DirectServerChannelInfo }
    def selected = channels.find { it.originalChannelName==channel }
    if (!selected) throw new IllegalStateException('Missing '+channel)
    channels.each { c -> display.setChannelSelected(c,c==selected) }
    def contrastKey = 'islet.v33.contrast.'+tag+'.'+channel
    if (!viewer.view.properties.containsKey(contrastKey)) {
        display.autoSetDisplayRange(selected)
        viewer.view.properties.put(contrastKey,true)
    }
    selected.setLUTColor(255,255,255)
    viewer.overlayOptions.setShowAnnotations(false)
    viewer.overlayOptions.setShowDetections(false)
    viewer.overlayOptions.setShowPixelClassification(layer != null)
    if (layer) {
        def fields = GsonTools.getInstance().fromJson(new File(directory,'fields.json').text,List)
        def tiles = [:]
        fields.each { f ->
            def region = ImageRegion.createInstance(f.x as int,f.y as int,f.width as int,f.height as int,0,0)
            tiles[region] = ImageIO.read(new File(directory,f.tile+'/'+layer+'.png'))
        }
        def overlay = new BufferedImageOverlay(viewer,tiles)
        viewer.customOverlayLayers.add(overlay)
        viewer.view.properties.put(key,overlay)
    }
    viewer.repaint()
}
if (Platform.isFxApplicationThread()) choose() else Platform.runLater(choose as Runnable)
