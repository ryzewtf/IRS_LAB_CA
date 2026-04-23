// ==========================
// 1. DEFINE REGION (AOI)
// ==========================
var geometry = ee.Geometry.Polygon(
  [[[74.97063819374054, 30.16341413761929],
    [74.93424598182648, 30.10729628680291],
    [74.97990790809601, 30.047283224268067],
    [75.00600043739288, 30.016965771687193],
    [75.09698096717804, 30.04936349365734],
    [75.1714820047757, 30.103732171651597],
    [75.1114005228421, 30.138476809798572],
    [75.0176734110257, 30.173209219813984]]]);

Map.centerObject(geometry, 11);
Map.addLayer(geometry, {color: 'd63000'}, 'AOI - Punjab Agriculture Belt');


// ==========================
// 2. SENTINEL-2 SR COLLECTION
// (S2_SR_HARMONIZED uses SCL band — more robust than QA60)
// ==========================
function maskS2sr(image) {
  // SCL classes to KEEP: 4=vegetation, 5=bare soil, 6=water,
  // 7=unclassified, 11=snow (keep for completeness)
  // REMOVE: 3=cloud shadow, 8=cloud medium, 9=cloud high, 10=thin cirrus
  var scl = image.select('SCL');
  var mask = scl.neq(3).and(scl.neq(8)).and(scl.neq(9)).and(scl.neq(10));
  return image.updateMask(mask)
              .divide(10000)
              .copyProperties(image, ['system:time_start']);
}

var s2 = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(geometry)
  .filterDate('2017-03-28', '2017-12-31') // SR available from ~2017 onwards
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 20))
  .map(maskS2sr);

print('Sentinel-2 SR collection size:', s2.size());


// ==========================
// 3. INDEX COMPUTATION
// ==========================
function computeChlorophyllIndices(image) {
  var B3 = image.select('B3'); // Green ~560nm
  var B4 = image.select('B4'); // Red ~665nm
  var B5 = image.select('B5'); // RE1 ~705nm
  var B6 = image.select('B6'); // RE2 ~740nm
  var B8 = image.select('B8'); // NIR ~842nm

  // MTCI = (B6 - B5) / (B5 - B4)
  var MTCI = B6.subtract(B5)
               .divide(B5.subtract(B4))
               .rename('MTCI');

  // CIre = (B8 / B5) - 1
  var CIre = B8.divide(B5)
               .subtract(1)
               .rename('CIre');

  // DATT = (B5 - B4) / (B5 * B4)
  var DATT = B5.subtract(B4)
               .divide(B5.multiply(B4))
               .rename('DATT');

  // MCARI = [(B5 - B4) - 0.2*(B5 - B3)] * (B5 / B4)
  var MCARI = B5.subtract(B4)
                .subtract(B5.subtract(B3).multiply(0.2))
                .multiply(B5.divide(B4))
                .rename('MCARI');

  // TCARI = 3 * [(B5 - B4) - 0.2*(B5 - B3) * (B5/B4)]
  var TCARI = B5.subtract(B4)
                .subtract(
                  B5.subtract(B3).multiply(0.2).multiply(B5.divide(B4))
                )
                .multiply(3)
                .rename('TCARI');

  return image
    .addBands(MTCI)
    .addBands(CIre)
    .addBands(DATT)
    .addBands(MCARI)
    .addBands(TCARI)
    .set('system:time_start', image.get('system:time_start'));
}

var s2_indices = s2.map(computeChlorophyllIndices);


// ==========================
// 4. SEASONAL MEDIAN MAPS
// ==========================
function seasonalComposite(collection, startDate, endDate) {
  return collection.filterDate(startDate, endDate).median();
}

// Kharif 2017 (Jun–Oct)
var kharif2017 = seasonalComposite(s2_indices, '2017-06-01', '2017-10-31');
// Rabi 2017 (Nov–Dec)
var rabi2017 = seasonalComposite(s2_indices, '2017-11-01', '2017-12-31');


// ==========================
// 5. VISUALISATION
// ==========================
var visMTCI = {bands: ['MTCI'], min: 0, max: 5, palette: ['#d73027','#fee08b','#91cf60','#1a9850']};
var visCIre = {bands: ['CIre'], min: 0, max: 8, palette: ['#ffffcc','#7fcdbb','#1d91c0','#0c2c84']};
var visDATT = {bands: ['DATT'], min: -0.5, max: 2, palette: ['#f7f7f7','#969696','#252525']};
var visMCARI = {bands: ['MCARI'], min: 0, max: 0.3, palette: ['#fff5eb','#fdae6b','#e6550d','#a63603']};
var visTCARI = {bands: ['TCARI'], min: 0, max: 0.5, palette: ['#f7fcf5','#a1d99b','#74c476','#00441b']};

Map.addLayer(kharif2017.clip(geometry), visMTCI, 'MTCI — Kharif 2017');
Map.addLayer(kharif2017.clip(geometry), visCIre, 'CIre — Kharif 2017');
Map.addLayer(kharif2017.clip(geometry), visDATT, 'DATT — Kharif 2017');
Map.addLayer(kharif2017.clip(geometry), visMCARI, 'MCARI — Kharif 2017');
Map.addLayer(kharif2017.clip(geometry), visTCARI, 'TCARI — Kharif 2017');


// ==========================
// 6. TIME SERIES CHARTS
// (individual per index)
// ==========================

var chartMTCI = ui.Chart.image.series({
  imageCollection: s2_indices.select('MTCI'),
  region: geometry,
  reducer: ee.Reducer.mean(),
  scale: 20,
  xProperty: 'system:time_start'
}).setChartType('LineChart')
  .setOptions({
    title: 'MTCI — MERIS Terrestrial Chlorophyll Index (2017)',
    vAxis: {title: 'MTCI Value'},
    hAxis: {title: 'Date'},
    colors: ['#1a9850'],
    lineWidth: 2,
    pointSize: 4,
    legend: {position: 'none'},
    interpolateNulls: true
  });
print(chartMTCI);

var chartCIre = ui.Chart.image.series({
  imageCollection: s2_indices.select('CIre'),
  region: geometry,
  reducer: ee.Reducer.mean(),
  scale: 20,
  xProperty: 'system:time_start'
}).setChartType('LineChart')
  .setOptions({
    title: 'CIred-edge — Chlorophyll Index Red Edge (2017)',
    vAxis: {title: 'CIre Value'},
    hAxis: {title: 'Date'},
    colors: ['#0c2c84'],
    lineWidth: 2,
    pointSize: 4,
    legend: {position: 'none'},
    interpolateNulls: true
  });
print(chartCIre);

var chartDATT = ui.Chart.image.series({
  imageCollection: s2_indices.select('DATT'),
  region: geometry,
  reducer: ee.Reducer.mean(),
  scale: 20,
  xProperty: 'system:time_start'
}).setChartType('LineChart')
  .setOptions({
    title: 'DATT Index (2017)',
    vAxis: {title: 'DATT Value'},
    hAxis: {title: 'Date'},
    colors: ['#636363'],
    lineWidth: 2,
    pointSize: 4,
    legend: {position: 'none'},
    interpolateNulls: true
  });
print(chartDATT);

var chartMCARI = ui.Chart.image.series({
  imageCollection: s2_indices.select('MCARI'),
  region: geometry,
  reducer: ee.Reducer.mean(),
  scale: 20,
  xProperty: 'system:time_start'
}).setChartType('LineChart')
  .setOptions({
    title: 'MCARI — Modified Chlorophyll Absorption Ratio Index (2017)',
    vAxis: {title: 'MCARI Value'},
    hAxis: {title: 'Date'},
    colors: ['#e6550d'],
    lineWidth: 2,
    pointSize: 4,
    legend: {position: 'none'},
    interpolateNulls: true
  });
print(chartMCARI);

var chartTCARI = ui.Chart.image.series({
  imageCollection: s2_indices.select('TCARI'),
  region: geometry,
  reducer: ee.Reducer.mean(),
  scale: 20,
  xProperty: 'system:time_start'
}).setChartType('LineChart')
  .setOptions({
    title: 'TCARI — Transformed Chlorophyll Absorption Ratio Index (2017)',
    vAxis: {title: 'TCARI Value'},
    hAxis: {title: 'Date'},
    colors: ['#238b45'],
    lineWidth: 2,
    pointSize: 4,
    legend: {position: 'none'},
    interpolateNulls: true
  });
print(chartTCARI);


// ==========================
// 7. COMBINED NORMALISED CHART
// (manual normalise — no Object.assign)
// ==========================
function normalise(image) {
  var MTCI_n = image.select('MTCI') .subtract(0).divide(5 ).rename('MTCI_n');
  var CIre_n = image.select('CIre') .subtract(0).divide(8 ).rename('CIre_n');
  var DATT_n = image.select('DATT') .subtract(0).divide(2 ).rename('DATT_n');
  var MCARI_n = image.select('MCARI').subtract(0).divide(0.3).rename('MCARI_n');
  var TCARI_n = image.select('TCARI').subtract(0).divide(0.5).rename('TCARI_n');
  return ee.Image([MTCI_n, CIre_n, DATT_n, MCARI_n, TCARI_n])
           .copyProperties(image, ['system:time_start']);
}

var s2_norm = s2_indices.map(normalise);

var chartAll = ui.Chart.image.series({
  imageCollection: s2_norm.select(
    ['MTCI_n','CIre_n','DATT_n','MCARI_n','TCARI_n']),
  region: geometry,
  reducer: ee.Reducer.mean(),
  scale: 20,
  xProperty: 'system:time_start'
}).setChartType('LineChart')
  .setOptions({
    title: 'All Chlorophyll Indices — Normalised (0–1) Time Series 2017',
    vAxis: {title: 'Normalised Value (0–1)', minValue: 0, maxValue: 1},
    hAxis: {title: 'Date'},
    lineWidth: 2,
    pointSize: 3,
    legend: {position: 'right'},
    interpolateNulls: true,
    series: {
      0: {color: '#1a9850'},
      1: {color: '#0c2c84'},
      2: {color: '#636363'},
      3: {color: '#e6550d'},
      4: {color: '#238b45'}
    }
  });
print(chartAll);

// ==========================
// 8. CONSOLE SUMMARY
// ==========================
print('── Index Reference ──────────────────────────────────');
print('MTCI = (B6-B5)/(B5-B4)');
print('CIre = (B8/B5) - 1');
print('DATT = (B5-B4)/(B5*B4)');
print('MCARI = [(B5-B4) - 0.2*(B5-B3)] * (B5/B4)');
print('TCARI = 3 * [(B5-B4) - 0.2*(B5-B3)*(B5/B4)]');
print('Source: COPERNICUS/S2_SR_HARMONIZED | SCL cloud mask');
print('AOI: Punjab agriculture belt, Ludhiana region');