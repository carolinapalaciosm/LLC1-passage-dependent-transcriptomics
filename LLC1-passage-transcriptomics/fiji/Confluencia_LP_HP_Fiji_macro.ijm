// ============================================================
// Confluencia_LP_HP_Fiji_macro.ijm
//
// Cuantifica % de confluencia (area ocupada por celulas) en imagenes
// de campo claro, sin marcaje, por lote, para la estructura:
//   <carpeta raiz>/LP/Fase1..4/*.tif
//   <carpeta raiz>/HP/Fase1..4/*.tif
//
// Metodo: resta de fondo (rolling ball) + umbral local adaptativo
// (Phansalkar), robusto a iluminacion despareja tipica de campo claro
// sin necesidad de ningun plugin externo (solo Fiji base).
//
// Salida:
//   - Confluencia_resultados.csv  (Condicion, Fase, Archivo, %Confluencia)
//   - <carpeta raiz>/_masks/<Condicion>/<Fase>/<archivo>_mask.png
//     (mascara binaria, para que revises visualmente unas cuantas
//      imagenes por grupo ANTES de confiar en los numeros del batch)
//
// COSAS A REVISAR/AJUSTAR SEGUN TUS IMAGENES:
//   - radius (linea ~40): radio del umbral local. Subilo si tus celulas
//     son grandes/poca magnificacion; bajalo si son chicas/alta magnificacion.
//   - bgRadius (linea ~39): radio de la resta de fondo (rolling ball).
//   - Si la mascara sale "al reves" (fondo blanco, celulas negras),
//     cambiar "white" por "black" en la linea de Auto Local Threshold.
// ============================================================

run("Close All");
roiManager("reset");

rootDir = getDirectory("Selecciona la carpeta raiz (que contiene las subcarpetas LP y HP)");
condiciones = newArray("LP", "HP");
fases = newArray("Fase1", "Fase2", "Fase3", "Fase4");

bgRadius = 50;   // resta de fondo (rolling ball), en pixeles
radius   = 15;   // radio del umbral local adaptativo (Phansalkar), en pixeles

// tabla de resultados
run("Clear Results");
fila = 0;

setBatchMode(true);

for (c = 0; c < condiciones.length; c++) {
    cond = condiciones[c];
    for (f = 0; f < fases.length; f++) {
        fase = fases[f];
        inDir = rootDir + cond + File.separator + fase + File.separator;
        if (!File.exists(inDir)) {
            print("AVISO: no existe " + inDir + " -- se salta.");
            continue;
        }
        maskDir = rootDir + "_masks" + File.separator + cond + File.separator + fase + File.separator;
        File.makeDirectory(rootDir + "_masks" + File.separator);
        File.makeDirectory(rootDir + "_masks" + File.separator + cond + File.separator);
        File.makeDirectory(maskDir);

        lista = getFileList(inDir);
        for (i = 0; i < lista.length; i++) {
            nombre = lista[i];
            if (!(endsWith(toLowerCase(nombre), ".tif") || endsWith(toLowerCase(nombre), ".tiff"))) continue;

            open(inDir + nombre);
            idOriginal = getImageID();
            tituloOriginal = getTitle();

            // 8-bit para trabajar con umbral
            run("8-bit");

            // Resta de fondo: corrige iluminacion despareja del campo claro
            run("Subtract Background...", "rolling=" + bgRadius + " light");

            // Umbral local adaptativo: robusto a contraste bajo/despareja
            // "white" = objetos (celulas) quedan en blanco (255) en la mascara.
            // Si tus celulas son mas OSCURAS que el fondo, dejar "white".
            // Si tus celulas son mas CLARAS que el fondo, cambiar a "black"
            // (y revisar la mascara para confirmar que coincide con las celulas).
            run("Auto Local Threshold", "method=Phansalkar radius=" + radius + " parameter_1=0 parameter_2=0 white");

            // Limpieza: elimina ruido de 1-2 px y rellena huecos chicos dentro de celulas
            run("Despeckle");
            run("Open");  // erosion+dilation: saca puntos sueltos
            run("Close-"); // dilation+erosion: rellena huequitos

            // % de area ocupada (confluencia) = fraccion de pixeles blancos
            getStatistics(area, mean, min, max, std, histogram);
            totalPix = getWidth() * getHeight();
            blancos = histogram[255];
            pctConfluencia = (blancos / totalPix) * 100;

            setResult("Condicion", fila, cond);
            setResult("Fase", fila, fase);
            setResult("Archivo", fila, tituloOriginal);
            setResult("PctConfluencia", fila, pctConfluencia);
            fila++;

            // Guarda la mascara para revision visual
            saveAs("PNG", maskDir + replace(tituloOriginal, "\\.(tif|tiff)$", "") + "_mask.png");

            close("*");
        }
    }
}

setBatchMode(false);
updateResults();
saveAs("Results", rootDir + "Confluencia_resultados.csv");

print("Listo. Resultados en: " + rootDir + "Confluencia_resultados.csv");
print("Mascaras para revision visual en: " + rootDir + "_masks" + File.separator);
