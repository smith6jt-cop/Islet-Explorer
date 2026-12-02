// Navigate to the submitted screenshot and compare registered layers on the raw PDPN.
import javafx.application.Platform
import javax.imageio.ImageIO
import qupath.fx.dialogs.Dialogs
import qupath.lib.display.DirectServerChannelInfo
import qupath.lib.gui.QuPathGUI
import qupath.lib.gui.viewer.overlays.BufferedImageOverlay
import qupath.lib.io.GsonTools
import qupath.lib.regions.ImageRegion

def gui=QuPathGUI.getInstance()
if (!gui?.viewer?.imageData || !gui.project) return
def showField={
    def viewer=gui.viewer
    if (gui.project.getEntry(viewer.imageData)?.getMetadataValue('Donor')!='ND_6232') {
        Dialogs.showMessageDialog('Submitted vessel field','Open ND_6232 in the v33 project to view this field.')
        return
    }
    def dir=gui.project.path.parent.resolve('review/comparisons/ND_6232/submitted/comparisons').toFile()
    def fields=GsonTools.getInstance().fromJson(new File(dir,'fields.json').text,List)
    def modes=['Current v33 outlines':'final','Before local preprocessing':'before_normalization','Locally normalized PDPN':'normalized','Earlier fragment gate':'before_extension','Removed PDPN pixels':'removed','Raw PDPN':null,
               'PDPN, SMA and CD31':null,'Added PDPN pixels':'added','Nerve and CD31-only competition':'competition','PDPN with CD34 priority':'priority']
    def state=viewer.view.properties
    def previous=state['islet.v33.submitted.field']
    def name=Dialogs.showChoiceDialog('ND_6232 review','Field',fields*.name,previous ?: 'Circled class boundaries')
    if (!name) return
    def choice=Dialogs.showChoiceDialog('ND_6232 review','Display over raw PDPN',modes.keySet().toList(),
                                        state['islet.v33.submitted.mode'] ?: 'Current v33 outlines')
    if (!choice) return
    def f=fields.find { it.name==name }
    def old=state.remove('islet.v33.fieldOverlay')
    if (old!=null) {
        viewer.imageDataProperty().removeListener(old)
        viewer.customOverlayLayers.remove(old)
    }
    def options=viewer.overlayOptions
    options.setShowAnnotations(false)
    options.setShowDetections(false)
    def display=viewer.imageDisplay
    def channels=display.availableChannels().findAll{it instanceof DirectServerChannelInfo}
    def lut=choice=='PDPN, SMA and CD31' ? [PDPN:[0,255,90],SMA:[255,60,40],CD31:[80,145,255]] : [PDPN:[255,255,255]]
    assert channels*.originalChannelName.containsAll(lut.keySet())
    channels.each { c ->
        def color=lut[c.originalChannelName]
        display.setChannelSelected(c,color!=null)
        if (color) {
            def markerKey='islet.v33.submitted.range.'+c.originalChannelName
            if (!state.containsKey(markerKey)) {
                display.autoSetDisplayRange(c)
                state[markerKey]=true
            }
            c.setLUTColor(color[0] as int,color[1] as int,color[2] as int)
        }
    }
    int x=f.x,y=f.y,w=f.width,h=f.height
    def layer=modes[choice]
    options.setShowPixelClassification(layer!=null)
    if (layer!=null) {
        def image=ImageIO.read(new File(dir,f.tile+'/'+layer+'.png'))
        def region=ImageRegion.createInstance(x,y,w,h,0,0)
        def overlay=new BufferedImageOverlay(viewer,[(region):image])
        viewer.customOverlayLayers.add(overlay)
        state['islet.v33.fieldOverlay']=overlay
    }
    if (previous!=name || viewer.centerPixelX<x || viewer.centerPixelX>x+w || viewer.centerPixelY<y || viewer.centerPixelY>y+h) {
        viewer.setDownsampleFactor(Math.max(0.35d,1.1d*Math.max(w/viewer.view.width,h/viewer.view.height)))
        viewer.setCenterPixelLocation(x+w/2d,y+h/2d)
    }
    state['islet.v33.submitted.field']=name
    state['islet.v33.submitted.mode']=choice
    viewer.repaint()
}
if (Platform.isFxApplicationThread()) showField() else Platform.runLater(showField as Runnable)
