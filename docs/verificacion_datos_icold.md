# Verificación del CSV de Canari contra el libro del Tema A

El CSV de Canari coincide con `ThemeA_data_fmt03.xlsx` en las fechas y en `cb2`, `cb3`, el nivel y las dos temperaturas. Con tolerancia absoluta 0, la diferencia máxima es 0. No recalculé los resultados: la serie que usa el repositorio es esa, y el filtro de estimación no descarta ninguna de esas lecturas.

## Fuente oficial

El libro está en el zip público del Tema A, enlazado desde la página del taller:

- Página: <https://icold-bw2022.fgg.uni-lj.si/theme-a-2/>, enlace «Archive [ZIP]».
- Zip: <https://icold-bw2022.fgg.uni-lj.si/wp-content/uploads/2021/09/Theme_A_16th_ICOLD_BW.zip>
- Dentro del zip: `07 Delivered to participants/Measurement_data/ThemeA_data_fmt03.xlsx`
- Formulación: <https://icold-bw2022.fgg.uni-lj.si/wp-content/uploads/2021/09/Therme_A_unified_published_version_2021-08-02.pdf>

La copia usada es una copia local fuera del repo y no se commitea. El CSV comparado es el de Canari con el SHA-256 que fija `src/causal_dams/data.py`:

- CSV `4688ac19d01bd623d055cd0831a4853c7d734afabb73262fec7fc9c8d883914a`
- fmt03 `e360ea9b14ed992a91b5b20dae77aec77a2f125879c77c9e5aa3a7395943778d`

En este workspace `data/raw/` está en `.gitignore` y no había copia local. Usé la copia ya descargada de `causal-dams-material`, el mismo hash.

## Comparación con fmt03

Ambos archivos tienen 8401 filas diarias, del 1995-01-01 al 2017-12-31, sin fechas de más ni duplicadas. Los huecos coinciden: un valor falta en el CSV exactamente cuando falta en el libro.

| Serie del CSV | Columna del libro | Pares no nulos | Solo en uno | Máximo \|diferencia\| |
| --- | --- | ---: | ---: | ---: |
| `cb2` | `CB2_236_196` | 688 | 0 | 0 |
| `cb3` | `CB3_195_161` | 681 | 0 | 0 |
| `water level` | `Water_Level` | 8368 | 0 | 0 |
| `temperature a` | `Ta` | 8401 | 0 | 0 |
| `temperature b` | `Tb` | 8401 | 0 | 0 |

La tolerancia de aceptación es 0. También conté pares por encima de 1e-9, 1e-6, 1e-3 y 1e-2: en los cinco casos son 0. Las lecturas de péndulo van del 2000-01-19 al 2012-12-31 en los dos archivos.

`load_icold` y `sensor_frame` dejan esas 688 y 681 filas. El corte en 2000-01-01, la media móvil de 90 días y el nivel a 60 días no eliminan ninguna lectura de péndulo, porque el nivel y la temperatura siguen hasta 2017. El 688 y el 681 del informe son el número de celdas no vacías del CSV, que es el número de días con lectura en fmt03.

## Por qué la formulación dice 703 y 698

La tabla 1 de la formulación cuenta la serie original, antes del promedio diario. Para 2000–2012 anota 703 mediciones de `CB2_236_196` y 698 de `CB3_195_161`, con frecuencia media de una semana y media. El mismo PDF describe fmt03 así:

> An excel file with all variables in one sheet with a common time vector in the format dd/mm/yyyy (‘ThemeA_data_fmt03.xlsx’). This is a transformation of the original dataset: if more than one record is available for some variable within one day, the mean value is taken. As a result, the number of records is lower than in the original dataset.

Esa serie original es `ThemeA_data_fmt01.xlsx`, en el mismo zip. Tiene 703 valores numéricos de CB2 y 698 de CB3. El resto de filas de esas hojas están en blanco: son el período de pronóstico, que la formulación deja vacío. Esas celdas en blanco no entran en el 703 ni en el 698.

El promedio diario las reduce así:

- CB2: 703 lecturas en 688 días. Hay 15 días con dos lecturas y ninguno con más de dos. 703 − 15 = 688.
- CB3: 698 lecturas en 681 días. Hay 17 días con dos lecturas. 698 − 17 = 681.

El promedio de cada día coincide con fmt03. La diferencia absoluta máxima es 3.6e-15 mm en CB2 y 4.4e-16 mm en CB3, por debajo de 1e-9. El 2000-06-09, CB2 mide −19.25 mm a las 07:07 y −19.09 mm a las 09:51; el promedio y fmt03 valen −19.17 mm. El mismo día, CB3 mide −3.63 mm y −3.59 mm; el promedio y fmt03 valen −3.61 mm. Otros dos días de CB2: el 2000-07-27, −18.74 y −19.64 dan −19.19; el 2000-10-10, −16.83 y −15.80 dan −16.315.

El nivel y las temperaturas de la tabla 1 también son los de fmt01: 9736 lecturas de nivel y 8401 de cada temperatura, de 1995 a 2017. En fmt03 y en el CSV quedan 8368 niveles y 8401 temperaturas. Las temperaturas ya eran diarias: Ta coincide exactamente y Tb difiere a lo sumo 4.0e-16 °C. El nivel original tiene hasta cuatro lecturas por día (1258 días con más de una). Su promedio diario y fmt03 comparten los mismos 8368 días. En 58 días la diferencia es 5e-4 m, el redondeo del promedio a tres decimales, y en ninguno pasa de 1e-3 m. El 2016-07-18 las cuatro lecturas promedian 210.5375 m y fmt03 guarda 210.538 m. Otros dos residuos del mismo tamaño: 2017-10-19 (215.1775 frente a 215.178) y 2005-07-08 (234.9525 frente a 234.952). Hay miles de días con una diferencia distinta de cero y menor que 1e-9 m: es el residuo binario de los decimales del Excel, no otra serie.

El CSV reproduce fmt03, incluido ese nivel ya redondeado. No reproduce el promedio sin redondear de fmt01.

## Recálculo

No corrí el análisis. Entre el CSV y fmt03 no hay ninguna diferencia en las cinco series, así que los coeficientes, las figuras y el PDF seguirían saliendo de los mismos números. El residuo de 0.5 mm está entre fmt01 y el libro diario; el repositorio ya usa el libro diario a través del CSV.

## Licencia

La fuente oficial no declara una licencia para estas mediciones. No infiero una.

Revisé el texto completo de la formulación, el zip y las páginas `https://icold-bw2022.fgg.uni-lj.si/`, `/about/`, `/programme/`, `/submission/`, `/conference-fees/`, `/theme-a-2/`, `/theme-b-2/`, `/theme-c-3/` y `/open-theme/`. No aparece «license», «licence», «licencia», «terms of use» ni «all rights» aplicado a los datos.

Lo único parecido, y no es una licencia de las mediciones:

- El pie de todas esas páginas dice: «Copyright © 2026 ICOLD-BW2022». Es el pie del sitio.
- `Excel_templates/Read_me.txt`, dentro del zip, dice: «The Excel templates for reporting data will be delivered to all participants that have announced their interest to participate.» Habla de las planillas de entrega de resultados, no de `ThemeA_data_fmt03.xlsx`.

Confirmar la licencia con EDF o con los organizadores sigue pendiente. El zip estaba enlazado en público; no hizo falta registrarse para bajarlo.

## Qué no quedó verificado

No comparé celda a celda `ThemeA_data_fmt02.xlsx`. La formulación lo describe como otra vista, con hora y varias filas por día, y el encargo era el libro diario fmt03. No reejecuté los modelos ni abrí las figuras. No usé copias del libro alojadas fuera de `icold-bw2022.fgg.uni-lj.si`.

## Comandos

Descarga, solo desde el host del taller:

```text
Invoke-WebRequest https://icold-bw2022.fgg.uni-lj.si/wp-content/uploads/2021/09/Theme_A_16th_ICOLD_BW.zip
Invoke-WebRequest https://icold-bw2022.fgg.uni-lj.si/wp-content/uploads/2021/09/Therme_A_unified_published_version_2021-08-02.pdf
```

Comparación:

```text
python scripts/comparar_icold.py ^
  --csv ..\causal-dams-material\data\raw\icold_2022.csv ^
  --fmt03 ..\icold-bw2022-oficial\ThemeA_data_fmt03.xlsx ^
  --fmt01 ..\icold-bw2022-oficial\ThemeA_data_fmt01.xlsx ^
  --tolerancia 0
```

El intérprete usado fue el de `causal-dams-material\.venv`, que tiene pandas 3.1.1 y python-calamine. Salió con código 0 y la línea `resultado: coinciden`.

Conteo que conserva el código del repo, sin reajustar modelos:

```text
python -c "from causal_dams.data import load_icold, sensor_frame; raw = load_icold(r'..\causal-dams-material\data\raw\icold_2022.csv');
print({s: len(sensor_frame(raw, s)) for s in ('cb2', 'cb3')})"
```

Imprime `{'cb2': 688, 'cb3': 681}`.
