// ============================================================
// FINAL SCRIPT — ALL INDICES + IMPROVED VISUALIZATION (2017)
// ============================================================

// ==========================
// 1. AOI
// ==========================
var geometry = ee.Geometry.Polygon(
  [[[74.9706,30.1634],[74.9342,30.1072],[74.9799,30.0472],
    [75.0060,30.0169],[75.0969,30.0493],[75.1714,30.1037],
    [75.1114,30.1384],[75.0176,30.1732]]]);

Map.centerObject(geometry, 11);


// ============================================================
// 2. LOAD DATA
// ==========================================================
var s2 = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(geometry)
  .filterDate('2017-01-01', '2017-12-31')
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 70));


// ============================================================
// 3. ADD INDICES
// ==========================================================
var s2Indices = s2.map(function(img) {

  var scaled = img.divide(10000);

  var ndwi = scaled.normalizedDifference(['B3','B8']).rename('NDWI');
  var ndmi = scaled.normalizedDifference(['B8','B11']).rename('NDMI');
  var wbi  = scaled.select('B8').divide(scaled.select('B11')).rename('WBI');
  var pri  = scaled.normalizedDifference(['B3','B2']).rename('PRI');

  return scaled.addBands([ndwi, ndmi, wbi, pri])
               .set('system:time_start', img.get('system:time_start'));
});


// ============================================================
// 4. SAFETY FIX
// ==========================================================
var safeCollection = ee.ImageCollection(
  ee.Algorithms.If(
    s2Indices.size().gt(0),
    s2Indices,
    ee.ImageCollection([
      ee.Image.constant([0,0,0,0])
        .rename(['NDWI','NDMI','WBI','PRI'])
        .set('system:time_start', ee.Date('2017-01-01'))
    ])
  )
);


// ============================================================
// 5. MEDIAN IMAGE
// ==========================================================
var median = safeCollection.median().clip(geometry);


// NDWI (water detection)
Map.addLayer(median.select('NDWI'), {
  min: -0.3,
  max: 0.3,
  palette: ['8B0000','FF8C00','FFFF00','00FFFF','0000FF']
}, 'NDWI (Improved)');


// NDMI (moisture)
Map.addLayer(median.select('NDMI'), {
  min: -0.3,
  max: 0.5,
  palette: ['8B0000','FF4500','FFA500','ADFF2F','006400']
}, 'NDMI (Improved)');


// WBI (normalized for better contrast)
var wbiNorm = median.select('WBI').unitScale(0.8, 1.2);

Map.addLayer(wbiNorm, {
  min: 0,
  max: 1,
  palette: ['8B0000','FF6347','FFD700','00CED1','00008B']
}, 'WBI (Improved)');


// PRI (enhanced contrast)
var priEnhanced = median.select('PRI').multiply(5);

Map.addLayer(priEnhanced, {
  min: -0.5,
  max: 0.5,
  palette: ['8B0000','FF4500','FFD700','ADFF2F','006400']
}, 'PRI (Improved)');


// ============================================================
// 7. INDIVIDUAL GRAPHS
// ==========================================================
print(ui.Chart.image.series({
  imageCollection: safeCollection.select('NDWI'),
  region: geometry,
  reducer: ee.Reducer.mean(),
  scale: 20
}).setOptions({title:'NDWI Time Series'}));

print(ui.Chart.image.series({
  imageCollection: safeCollection.select('NDMI'),
  region: geometry,
  reducer: ee.Reducer.mean(),
  scale: 20
}).setOptions({title:'NDMI Time Series'}));

print(ui.Chart.image.series({
  imageCollection: safeCollection.select('WBI'),
  region: geometry,
  reducer: ee.Reducer.mean(),
  scale: 20
}).setOptions({title:'WBI Time Series'}));

print(ui.Chart.image.series({
  imageCollection: safeCollection.select('PRI'),
  region: geometry,
  reducer: ee.Reducer.mean(),
  scale: 20
}).setOptions({title:'PRI Time Series'}));


// ============================================================
// 8. COMBINED GRAPH
// ==========================================================
print(ui.Chart.image.series({
  imageCollection: safeCollection.select(['NDWI','NDMI','WBI','PRI']),
  region: geometry,
  reducer: ee.Reducer.mean(),
  scale: 20
}).setOptions({
  title: 'All Indices Time Series',
  lineWidth: 2
}));


// ============================================================
// 9. AREA
// ==========================================================
print('AOI Area (sq km):', geometry.area().divide(1e6));