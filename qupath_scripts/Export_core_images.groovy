// Saves a small image of every (non-missing) TMA core with only 5 channels:
// DAPI, Pan-Cytokeratin, NECTIN-4, CD8, CD3e. About 1 µm per pixel.
// Output: a "core_images" folder inside the project folder. Nothing in the project is changed.

import qupath.lib.images.servers.TransformedServerBuilder
import qupath.lib.regions.RegionRequest

def server = getCurrentServer()
def names = server.getMetadata().getChannels().collect { it.getName() }
def want = ["DAPI", "Pan-Cytokeratin", "NECTIN-4", "CD8", "CD3e"]
def idx = want.collect { n ->
    int i = names.indexOf(n)
    if (i < 0) throw new RuntimeException("Channel not found: " + n + ". Channels are: " + names)
    i
} as int[]
def sub = new TransformedServerBuilder(server).extractChannels(idx).build()

double px = server.getPixelCalibration().getAveragedPixelSizeMicrons()
double ds = Math.max(1.0, 1.0 / px)   // aim for ~1 µm per pixel

def outDir = buildFilePath(PROJECT_BASE_DIR, "core_images")
mkdirs(outDir)

def cores = getTMACoreList().findAll { !it.isMissing() }
int n = 0
for (core in cores) {
    def req = RegionRequest.createInstance(sub.getPath(), ds, core.getROI())
    writeImageRegion(sub, req, buildFilePath(outDir, core.getName() + ".ome.tif"))
    n++
    println "Saved ${core.getName()} (${n} of ${cores.size()})"
}
println "Done! Pixel size was ${px} µm, downsample ${ds}. Images are in: ${outDir}"
