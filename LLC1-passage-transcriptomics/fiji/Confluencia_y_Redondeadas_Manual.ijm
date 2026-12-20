// ============================================================
// Confluencia_y_Redondeadas_Manual.ijm
//
// Combina:
//   1) Confluencia TOTAL automatica (metodo ya validado, funciono
//      bien y consistente en las pruebas anteriores: ~93%).
//   2) Marcado MANUAL de celulas/racimos redondeados-desprendidos
//      (vos los marcas a ojo, con contornos a mano alzada -- esto
//      reemplaza los intentos automaticos que no funcionaron bien).
//
// De ahi calcula:
//   - % area redondeadas (de tus contornos manuales)
//   - % area adherida = confluencia total - % area redondeadas
//   - cuantas redondeadas marcaste (conteo)
//
// COMO USARLA:
//   1. Plugins > Macros > Edit... -> abrir este archivo -> Run.
//   2. Elegi la imagen TIFF.
//   3. Elegi la carpeta de salida.
//   4. Esperá unos segundos (calcula la confluencia sola).
//   5. Te va a aparecer un cartel pidiendo que marques las
//      redondeadas: con la herramienta de seleccion a mano alzada
//      (ya queda seleccionada sola), dibuja un contorno flojo
//      alrededor de CADA celula/racimo redondeado que veas, y
//      despues de cada uno apreta la tecla 't' (se agrega a la
//      ventana "ROI Manager" que se abre sola).
//   6. Cuando terminaste de marcar TODAS las que ves, apreta OK
//      en el cartel.
//   7. Te muestra un resumen en pantalla y guarda:
//        <nombre>_resumen_final.csv   (los 4 numeros)
//        <nombre>_ROIs_redondeadas.zip (tus contornos, por si
//           queres revisarlos o volver a abrirlos despues)
//
//   Repetir para cada imagen (una por una).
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

run("Set Scale...", "distance=0 known=0 unit=pixel");
run("8-bit");

// ---- 1) Confluencia total automatica ----
run("Duplicate...", "title=forA");
run("Subtract Background...", "rolling=50 light");
run("Auto Local Threshold", "method=Phansalkar radius=15 parameter_1=0 parameter_2=0 white");
run("Despeckle");
rename("maskA");
getHistogram(values, counts, 256);
pctConfluenceTotal = (counts[255] / totalPix) * 100;
close(); // cierra maskA, la imagen original (orig) sigue intacta

// ---- 2) Marcado manual de redondeadas/desprendidas ----
selectImage(orig);
roiManager("reset");
setTool("freehand");
waitForUser("Marca las redondeadas",
    "Con la herramienta de mano alzada, dibuja un contorno flojo\n" +
    "alrededor de CADA celula o racimo redondeado/desprendido.\n" +
    "Despues de cada contorno, apreta la tecla 't' para agregarlo\n" +
    "al ROI Manager.\n\n" +
    "Cuando termines de marcar TODAS las que ves, apreta OK.");

nRounded = roiManager("count");
sumAreaRounded = 0;
if (nRounded > 0) {
    run("Set Measurements...", "area redirect=None decimal=3");
    roiManager("deselect");
    roiManager("measure");
    for (i = 0; i < nRounded; i++) {
        sumAreaRounded += getResult("Area", i);
    }
    roiManager("save", outDir + baseName + "_ROIs_redondeadas.zip");
}

pctAreaRounded = (sumAreaRounded / totalPix) * 100;
pctAreaAdhered = pctConfluenceTotal - pctAreaRounded;
if (pctAreaAdhered < 0) pctAreaAdhered = 0;

run("Clear Results");
setResult("Archivo", 0, title);
setResult("Magnificacion", 0, mag);
setResult("AnchoPx", 0, w);
setResult("AltoPx", 0, h);
setResult("PctConfluenciaTotal", 0, pctConfluenceTotal);
setResult("NumCelulasRedondeadas_manual", 0, nRounded);
setResult("PctAreaRedondeadas_manual", 0, pctAreaRounded);
setResult("PctAreaAdherida", 0, pctAreaAdhered);
updateResults();
saveAs("Results", outDir + baseName + "_resumen_final.csv");

showMessage("Listo",
    "Confluencia total: " + d2s(pctConfluenceTotal,1) + "%\n" +
    "Celulas redondeadas marcadas: " + nRounded + "\n" +
    "Area redondeadas: " + d2s(pctAreaRounded,1) + "%\n" +
    "Area adherida (confluencia - redondeadas): " + d2s(pctAreaAdhered,1) + "%\n\n" +
    "Guardado en:\n" + outDir);
