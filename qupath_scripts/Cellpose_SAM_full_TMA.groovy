// Cellpose-SAM segmentation of every AI053_1 core: nuclei on DAPI, expanded by 4 µm
// (same cell structure as the StarDist run, so nucleus / membrane measurements exist).
// Run ONLY in the AI053_1_cellpose_pilot project, on image AI053_1_NAC1_1.
// Safe to re-run: cores already finished are skipped. Saves after every core.
import qupath.ext.biop.cellpose.Cellpose2D

def projName = getProject()?.getPath()?.toString() ?: ''
if (!projName.contains('cellpose_pilot')) { Dialogs.showErrorMessage('Cellpose', 'Open AI053_1_cellpose_pilot first.'); return }
def entry = getProjectEntry()
if (!(entry?.getImageName() ?: '').contains('AI053_1_NAC1_1')) { Dialogs.showErrorMessage('Cellpose', 'Open AI053_1_NAC1_1 (slide 1) first.'); return }

def cellpose = Cellpose2D.builder('cpsam')
        .useCellposeSAM()                                   // cellpose 4 environment
        .pixelSize(0.5)                                     // µm per pixel for detection
        .channels('DAPI')                                   // nuclei
        .normalizePercentilesGlobal(0.1, 99.8, 10)          // same contrast scaling across a whole core
        .cellExpansion(4.0)                                 // grow nuclei into cells, as for StarDist
        .cellConstrainScale(1.5)
        .measureShape()
        .measureIntensity()                                 // all markers: nucleus, cytoplasm, membrane, cell
        .tempDirectory(new File(System.getProperty('user.home'), 'cellpose-temp'))   // outside iCloud
        .build()

def imageData = getCurrentImageData()
def cores = getTMACoreList().findAll { !it.isMissing() }
def todo = cores.findAll { it.getMetadata()?.get('cellpose_sam') != 'done' }
println "Cores total: ${cores.size()}, still to do: ${todo.size()}"

// Remove old cells from unfinished cores in one go (keeps memory low)
def old = todo.collectMany { c -> c.getChildObjects().findAll { it.isDetection() } }
removeObjects(old, false)
fireHierarchyUpdate()
println "Removed ${old.size()} old cells from unfinished cores"

def t0 = System.currentTimeMillis(); int i = 0
for (core in todo) {
    i++
    def t = System.currentTimeMillis()
    cellpose.detectObjects(imageData, [core])
    core.putMetadataValue('cellpose_sam', 'done')
    entry.saveImageData(imageData)
    def n = core.getChildObjects().findAll { it.isDetection() }.size()
    def mins = (System.currentTimeMillis() - t) / 60000.0
    def left = (System.currentTimeMillis() - t0) / 60000.0 / i * (todo.size() - i)
    println String.format('[%d/%d] %s: %d new cells, %.1f min (about %.0f min left)', i, todo.size(), core.getName(), n, mins, left)
}
fireHierarchyUpdate()
println String.format('ALL DONE in %.1f h', (System.currentTimeMillis() - t0) / 3600000.0)
