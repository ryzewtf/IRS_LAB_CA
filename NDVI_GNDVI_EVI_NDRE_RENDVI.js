// ==========================
// 1. DEFINE REGION (YOUR AOI)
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

Map.centerObject(geometry, 10);

// ==========================
// 2. LOAD SENTINEL-2 DATA
// ==========================
var s2 = ee.ImageCollection("COPERNICUS/S2_SR_HARMONIZED")
  .filterBounds(geometry)
  .filterDate('2016-01-01', '2016-12-31')
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 20));

// ==========================
// 3. CLOUD MASK FUNCTION (FIXED)
// ==========================
function maskS2(image) {
  var qa = image.select('QA60');
  
  // Bits 10 and 11 = clouds & cirrus
  var cloudBitMask = 1 << 10;
  var cirrusBitMask = 1 << 11;
  
  var mask = qa.bitwiseAnd(cloudBitMask).eq(0)
      .and(qa.bitwiseAnd(cirrusBitMask).eq(0));
  
  return image.updateMask(mask)
              .divide(10000) // scale reflectance
              .copyProperties(image, ["system:time_start"]);
}

// Apply mask
var s2_clean = s2.map(maskS2);

// ==========================
// 4. MEDIAN COMPOSITE
// ==========================
var image = s2_clean.median().clip(geometry);

// ==========================
// 5. CALCULATE INDICES
// ==========================

// NDVI
var NDVI = image.normalizedDifference(['B8', 'B4']).rename('NDVI');

// GNDVI
var GNDVI = image.normalizedDifference(['B8', 'B3']).rename('GNDVI');

// EVI
var EVI = image.expression(
  '2.5 * ((NIR - RED) / (NIR + 6 * RED - 7.5 * BLUE + 1))',
  {
    'NIR': image.select('B8'),
    'RED': image.select('B4'),
    'BLUE': image.select('B2')
  }
).rename('EVI');

// NDRE
var NDRE = image.normalizedDifference(['B8', 'B5']).rename('NDRE');

// RENDVI
var RENDVI = image.normalizedDifference(['B7', 'B5']).rename('RENDVI');
var SAVI = image.expression(
  '((NIR - RED) / (NIR + RED + 0.5)) * (1.5)', {
    'NIR': image.select('B8'),
    'RED': image.select('B4')
}).rename('SAVI');

Map.addLayer(SAVI, {min: 0, max: 1, palette: ['brown','yellow','green']}, 'SAVI');

// ==========================
// 6. VISUALIZATION PARAMS
// ==========================
var visParams = {
  min: -1,
  max: 1,
  palette: ['blue', 'white', 'green']
};

// ==========================
// 7. DISPLAY ON MAP
// ==========================
Map.addLayer(NDVI, visParams, 'NDVI');
Map.addLayer(GNDVI, visParams, 'GNDVI');
Map.addLayer(EVI, visParams, 'EVI');
Map.addLayer(NDRE, visParams, 'NDRE');
Map.addLayer(RENDVI, visParams, 'RENDVI');

// True color (for reference)
Map.addLayer(image, {bands: ['B4', 'B3', 'B2'], min:0, max:0.3}, 'True Color');

// ==========================
// 8. PRINT VALUES (OPTIONAL)
// ==========================
print('NDVI', NDVI);
print('GNDVI', GNDVI);
print('EVI', EVI);
print('NDRE', NDRE);
print('RENDVI', RENDVI);

// ==========================
// 9. TIME SERIES (NDVI)
// ==========================

// Function to compute NDVI per image
var addNDVI = function(img) {
  var ndvi = img.normalizedDifference(['B8', 'B4']).rename('NDVI');
  return img.addBands(ndvi);
};

// Apply to collection
var withNDVI = s2_clean.map(addNDVI);

// Create time series chart
var ndviChart = ui.Chart.image.series({
  imageCollection: withNDVI.select('NDVI'),
  region: geometry,
  reducer: ee.Reducer.mean(),
  scale: 10
})
.setOptions({
  title: 'NDVI Time Series (Punjab Agriculture Belt)',
  hAxis: {title: 'Date'},
  vAxis: {title: 'NDVI'},
  lineWidth: 2,
  pointSize: 3
});

print(ndviChart);

// ==========================
// 10. MULTI-INDEX CHART
// ==========================

var addAllIndices = function(img) {

  var ndvi = img.normalizedDifference(['B8', 'B4']).rename('NDVI');
  var gndvi = img.normalizedDifference(['B8', 'B3']).rename('GNDVI');

  var evi = img.expression(
    '2.5*((NIR-RED)/(NIR+6RED-7.5BLUE+1))',
    {
      'NIR': img.select('B8'),
      'RED': img.select('B4'),
      'BLUE': img.select('B2')
    }
  ).rename('EVI');

  var ndre = img.normalizedDifference(['B8', 'B5']).rename('NDRE');
  var rendvi = img.normalizedDifference(['B7', 'B5']).rename('RENDVI');

  return img.addBands([ndvi, gndvi, evi, ndre, rendvi]);
};

var multiCollection = s2_clean.map(addAllIndices);

var chart = ui.Chart.image.series({
  imageCollection: multiCollection.select(['NDVI', 'GNDVI', 'EVI','NDRE','RENDVI']),
  region: geometry,
  reducer: ee.Reducer.mean(),
  scale: 30   // ⚠️ also fix pixel error
})
.setOptions({
  title: 'Vegetation Indices Comparison',
  hAxis: {title: 'Date'},
  vAxis: {title: 'Index Value'},
  lineWidth: 2
});

print(chart);
// ==========================
// 12. SEPARATE CHARTS FOR EACH INDEX
// ==========================

// NDVI Chart
var ndviChart = ui.Chart.image.series({
  imageCollection: multiCollection.select('NDVI'),
  region: geometry,
  reducer: ee.Reducer.mean(),
  scale: 30
}).setOptions({
  title: 'NDVI Time Series',
  hAxis: {title: 'Date'},
  vAxis: {title: 'NDVI'},
  lineWidth: 2,
  colors: ['green']
});
print(ndviChart);


// GNDVI Chart
var gndviChart = ui.Chart.image.series({
  imageCollection: multiCollection.select('GNDVI'),
  region: geometry,
  reducer: ee.Reducer.mean(),
  scale: 30
}).setOptions({
  title: 'GNDVI Time Series',
  hAxis: {title: 'Date'},
  vAxis: {title: 'GNDVI'},
  lineWidth: 2,
  colors: ['blue']
});
print(gndviChart);


// EVI Chart
var eviChart = ui.Chart.image.series({
  imageCollection: multiCollection.select('EVI'),
  region: geometry,
  reducer: ee.Reducer.mean(),
  scale: 30
}).setOptions({
  title: 'EVI Time Series',
  hAxis: {title: 'Date'},
  vAxis: {title: 'EVI'},
  lineWidth: 2,
  colors: ['red']
});
print(eviChart);


// NDRE Chart
var ndreChart = ui.Chart.image.series({
  imageCollection: multiCollection.select('NDRE'),
  region: geometry,
  reducer: ee.Reducer.mean(),
  scale: 30
}).setOptions({
  title: 'NDRE Time Series',
  hAxis: {title: 'Date'},
  vAxis: {title: 'NDRE'},
  lineWidth: 2,
  colors: ['purple']
});
print(ndreChart);


// RENDVI Chart
var rendviChart = ui.Chart.image.series({
  imageCollection: multiCollection.select('RENDVI'),
  region: geometry,
  reducer: ee.Reducer.mean(),
  scale: 30
}).setOptions({
  title: 'RENDVI Time Series',
  hAxis: {title: 'Date'},
  vAxis: {title: 'RENDVI'},
  lineWidth: 2,
  colors: ['orange']
});
print(rendviChart);