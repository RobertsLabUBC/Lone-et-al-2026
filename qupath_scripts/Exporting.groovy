import java.util.zip.GZIPOutputStream

def imageName = getProjectEntry().getImageName().replace(' - resolution #1', '').replace('.qptiff', '')
def outDir = buildFilePath(PROJECT_BASE_DIR, "export")
mkdirs(outDir)
def outFile = new File(outDir, imageName + "_cells.tsv.gz")

def cells = getCellObjects()
if (cells.isEmpty()) {
    println "No cells found! Check that detection ran and the image is saved."
    return
}
println "Exporting ${cells.size()} cells... this can take several minutes."

def allNames = cells[0].getMeasurementList().getNames()
def means = allNames.findAll { n ->
    n.endsWith(": Mean") && (n.startsWith("Nucleus:") || n.startsWith("Cell:") || n.startsWith("Membrane:"))
}
def shape = ["Nucleus: Area µm^2", "Cell: Area µm^2", "Nucleus: Circularity"].findAll { allNames.contains(it) }
def cols = shape + means

def cal = getCurrentServer().getPixelCalibration()
double px = cal.getPixelWidthMicrons()
double py = cal.getPixelHeightMicrons()

def writer = new OutputStreamWriter(new GZIPOutputStream(new FileOutputStream(outFile)), "UTF-8")
writer.write((["Image", "Core", "Centroid X µm", "Centroid Y µm"] + cols).join("\t") + "\n")
int n = 0
for (c in cells) {
    def p = c.getParent()
    def coreName = p?.getName() ?: "None"
    def ml = c.getMeasurementList()
    def row = [imageName, coreName,
               String.format("%.1f", c.getROI().getCentroidX() * px),
               String.format("%.1f", c.getROI().getCentroidY() * py)]
    for (k in cols) {
        double v = ml.get(k)
        row << (Double.isNaN(v) ? "" : String.format("%.2f", v))
    }
    writer.write(row.join("\t") + "\n")
    n++
}
writer.close()
println "Done! Exported ${n} cells and ${cols.size()} measurements to ${outFile}"
