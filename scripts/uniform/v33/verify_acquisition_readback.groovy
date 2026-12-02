import qupath.lib.projects.ProjectIO
import qupath.lib.io.GsonTools
import qupath.lib.regions.RegionRequest
import qupath.lib.display.ImageDisplay
import qupath.lib.display.DirectServerChannelInfo
import java.awt.image.BufferedImage
import java.awt.Color
import java.nio.ByteBuffer
import java.security.MessageDigest
def root=new File(args[0]).canonicalFile, directory=new File(args[1]), tag=args[2]
def project=ProjectIO.loadProject(new File(root,'project.qpproj'),BufferedImage.class)
def entry=project.imageList.find {it.imageName==tag}
def record=GsonTools.getInstance().fromJson(new File(directory,tag+'.patch.json').text,Map)
def receipt=GsonTools.getInstance().fromJson(new File(root,'review/'+tag+'.json').text,Map)
def data=entry.readImageData()
try {
    def server=data.server
    def names=server.metadata.channels*.name
    def original=record.names.toList()
    original[8]='PDPN'
    original[9]='HLADR'
    assert names==original
    assert project.getEntry(data)?.ID == entry.ID
    assert server.URIs==entry.serverBuilder.URIs
    def view=ImageDisplay.create(data)
    def direct=view.availableChannels().findAll {it instanceof DirectServerChannelInfo}
    def pp=direct.find{it.channel==8}, hh=direct.find{it.channel==9}
    assert pp.originalChannelName=='PDPN' && hh.originalChannelName=='HLADR'
    assert pp.name.startsWith('PDPN') && hh.name.startsWith('HLADR')
    def buffers=['PDPN':ByteBuffer.allocate(2*record.compared.intValue()),'HLADR':ByteBuffer.allocate(2*record.compared.intValue())]
    record.coords.each { yx ->
        def reg=RegionRequest.createInstance(server.path,1d,yx[1] as int,yx[0] as int,32,32)
        def raster=server.readRegion(reg).raster
        buffers.each { marker,buf -> raster.getSamples(0,0,32,32,names.indexOf(marker),(int[])null).each {buf.putShort((short)it)} }
    }
    buffers.each {key,buf -> assert Arrays.equals(buf.array(),record.expected_bytes[key=='PDPN'?'HLADR':'PDPN'].decodeBase64())}
    def cells=data.hierarchy.cellObjects.collectEntries{[(it.ID):it]}
    assert cells.size()==receipt.cell_marker_entries_corrected
    int sample=0
    new File(root,'review/inputs/'+tag+'/cell_checks.tsv').eachLine { line ->
        def f=line.split('\t',-1)
        def m=cells[UUID.fromString(f[0])].measurementList
        ['Cell: PDPN: Mean','Cell: HLADR: Mean','Typing fold__PDPN','Typing fold__HLADR'].eachWithIndex { key,i->
            if (f[i+1]!='') {
                double ref=Double.parseDouble(f[i+1])
                assert Math.abs(m.get(key)-ref)<=Math.max(0.0002,Math.abs(ref)*0.0001)
            }
        }
        sample++
    }
    assert sample==1000
    def groups=data.hierarchy.annotationObjects.groupBy{it.pathClass?.toString()}
    def labels=[pdpn:'Lymphatic',nerve:'Nerve',cd31:'Capillary',cd34:'CD34 sensitive',collagen:'Collagen IV']
    def hashes=[:]
    labels.each{k,label->
        def objects=groups[label]
        assert objects.size()==receipt.layers[k].objects
        def mask=new BufferedImage(server.width,server.height,BufferedImage.TYPE_BYTE_GRAY)
        def pen=mask.createGraphics()
        try {pen.color=Color.WHITE;objects.each{pen.fill(it.ROI.shape)}} finally {pen.dispose()}
        def hash=MessageDigest.getInstance('SHA-256').digest(mask.raster.dataBuffer.data).encodeHex().toString()
        assert hash==receipt.layers[k].sha256
        hashes[k]=hash
    }
    def checks=[donor:tag,view_channels:[pp.name,hh.name],source:server.URIs*.toString(),raw_pixels_per_marker:record.compared,
        cells:cells.size(),uuid_measurement_samples:sample,verified_polygon_sha256:hashes]
    new File(directory,tag+'.'+args[3]+'.json').text=GsonTools.getInstance(true).toJson(checks)+'\n'
    println('Verified '+tag+' '+checks.view_channels+' '+cells.size()+' cells, '+hashes.size()+' mask hashes')
} finally {data.close()}
