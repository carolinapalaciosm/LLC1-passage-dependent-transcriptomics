// ============================================================
// Clasificacion_Redondeadas_vs_Adheridas_PRUEBA.ijm (version interactiva)
//
// COMO USARLA:
//   1. En Fiji: Plugins > Macros > Edit...  y abrir este archivo.
//   2. Apretar "Run" (o Ctrl+R).
//   3. Te va a pedir que elijas la imagen TIFF -- seleccionala.
//   4. Te va a pedir la carpeta donde guardar los resultados --
//      elegi o crea una carpeta (ej. una carpeta "Resultados_Confluencia"
//      al lado de tus imagenes).
//   5. Al terminar, en esa carpeta vas a tener 3 archivos nuevos
//      (mismo nombre base que tu imagen):
//        <nombre>_annotated.png   -> tu imagen original + numero rojo
//                                     sobre cada objeto que el algoritmo
//                                     detecto como "redondeado/desprendido"
//        <nombre>_objetos.csv     -> 1 fila por numero: Area, Circularidad,
//                                     Redondez, Solidez, posicion X/Y
//        <nombre>_resumen.csv     -> magnificacion, % confluencia total,
//                                     % area redondeadas, % area adherida,
//                                     cuantos objetos redondeados detecto
//
//   Repetir para cada imagen que quieras revisar (una por una).
//
//   Si el algoritmo marca cosas que claramente no son celulas redondeadas,
//   o se le escapan muchas, avisame y ajustamos "size=" y "circularity="
//   en la linea de Analyze Particles mas abajo.
// ============================================================

inPath = File.openDialog("Elegi la imagen TIFF a analizar");
outDir = getDirectory("Elegi la carpeta donde guardar los resultados");

run("Close All");
roiManager("reset");
run("Clear Results");

open(inPath);
orig = getImageID();
title = getTitle();
baseName = replace(title, "\\.(tif|tiff)$", "");
w = getWidth(); h = getHeight();
totalPix = w * h;
if (w >= 4000) mag = "10x"; else mag = "20x";

// Fuerza unidades en pixeles: el TIFF trae un DPI generico (300dpi,
// metadata de pantalla, NO calibracion real del microscopio) que
// Fiji podria interpretar como pulgadas y distorsionar los filtros
// de tamano/area si no lo anulamos.
run("Set Scale...", "distance=0 known=0 unit=pixel");
run("8-bit");

// ---- TIER A: mascara de CUALQUIER material celular (monocapa + redondeadas) ----
selectImage(orig);
run("Duplicate...", "title=forA");
run("Subtract Background...", "rolling=50 light");
run("Auto Local Threshold", "method=Phansalkar radius=15 parameter_1=0 parameter_2=0 white");
run("Despeckle");
rename("maskA");

// ---- TIER B: mascara de objetos BRILLANTES/redondeados ----
// v3: SIN resta de fondo (eso amplificaba ruido de textura parejo en
// toda la imagen, no solo los racimos reales -- lo vimos en la mascara
// de la prueba anterior: 3265 "objetos" = puro ruido). En vez de Otsu
// (que asume el objeto ocupa buena parte de la imagen, y acá las
// redondeadas son una minoria chica de pixeles), usamos un umbral de
// intensidad fijo sobre la imagen ORIGINAL: las redondeadas son mucho
// mas brillantes (reflectantes) que la monocapa, asi que tomamos el
// top ~2-3% de pixeles mas brillantes (calculado con datos reales de
// esta imagen: media=203, desvio=22 en escala 0-255 -> ese top 2-3%
// arranca alrededor de 240-246).
selectImage(orig);
run("Duplicate...", "title=forB");
setThreshold(240, 255);
run("Convert to Mask");
run("Close-");
run("Watershed");
rename("maskB_raw");

run("Set Measurements...", "area shape centroid redirect=None decimal=3");
run("Clear Results");
roiManager("reset");
run("Analyze Particles...", "size=80-8000 circularity=0.70-1.00 show=Nothing display exclude clear add");
nRounded = roiManager("count");

if (nRounded > 0) {
    for (i = 0; i < nRounded; i++) setResult("ID", i, i + 1);
    updateResults();
    saveAs("Results", outDir + baseName + "_objetos.csv");
}

newImage("maskB_clean", "8-bit black", w, h, 1);
roiManager("deselect");
for (i = 0; i < nRounded; i++) {
    roiManager("select", i);
    setColor(255);
    fill();
}
run("Select None");

imageCalculator("Subtract create", "maskA", "maskB_clean");
rename("maskAdhered");

function pctWhite(imgName) {
    selectWindow(imgName);
    getHistogram(values, counts, 256);
    return (counts[255] / totalPix) * 100;
}

pctConfluenceTotal = pctWhite("maskA");
pctRounded = pctWhite("maskB_clean");
pctAdhered = pctWhite("maskAdhered");

// ---- Imagen anotada: original + numero rojo sobre cada objeto redondeado ----
selectImage(orig);
run("RGB Color");
rename("annotated");
setFont("SansSerif", floor(w/80), "antialiased");
setColor(255, 40, 40);
roiManager("deselect");
for (i = 0; i < nRounded; i++) {
    roiManager("select", i);
    Roi.getBounds(bx, by, bw, bh);
    cx = bx + bw/2; cy = by + bh/2;
    drawString(""+(i+1), cx, cy);
}
run("Select None");

saveAs("PNG", outDir + baseName + "_annotated.png");
selectWindow("maskA"); saveAs("PNG", outDir + baseName + "_maskA_confluence.png");
selectWindow("maskB_clean"); saveAs("PNG", outDir + baseName + "_maskB_rounded.png");

run("Clear Results");
setResult("Archivo", 0, title);
setResult("Magnificacion", 0, mag);
setResult("AnchoPx", 0, w);
setResult("AltoPx", 0, h);
setResult("PctConfluenciaTotal", 0, pctConfluenceTotal);
setResult("PctAreaRedondeadas", 0, pctRounded);
setResult("PctAreaAdherida", 0, pctAdhered);
setResult("NumCelulasRedondeadasDetectadas", 0, nRounded);
updateResults();
saveAs("Results", outDir + baseName + "_resumen.csv");

showMessage("Listo", "Confluencia total: " + d2s(pctConfluenceTotal,1) + "%\n" +
            "Area redondeadas: " + d2s(pctRounded,1) + "%\n" +
            "Area adherida: " + d2s(pctAdhered,1) + "%\n" +
            "Objetos redondeados detectados: " + nRounded + "\n\n" +
            "Archivos guardados en:\n" + outDir);
