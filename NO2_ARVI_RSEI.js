// ==========================
// AOI
// ==========================
var geometry = geometry;
Map.centerObject(geometry, 10);

// ==========================
// Sentinel-2 Collection (2016)
// ==========================
var s2_col = ee.ImageCollection('COPERNICUS/S2_HARMONIZED')
  .filterBounds(geometry)
  .filterDate('2016-01-01', '2016-12-31')
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 20));

// ==========================
// FUNCTION: Add ARVI + RSEI
// ==========================
var addIndices = function(img) {
  
  // ARVI
  var arvi = img.expression(
    '(NIR - (2 * RED - BLUE)) / (NIR + (2 * RED - BLUE))',
    {
      'NIR': img.select('B8'),
      'RED': img.select('B4'),
      'BLUE': img.select('B2')
    }
  ).rename('ARVI');
  
  // NDVI
  var ndvi = img.normalizedDifference(['B8', 'B4']);
  
  // NDBI
  var ndbi = img.normalizedDifference(['B11', 'B8']);
  
  // Wetness proxy
  var wet = img.normalizedDifference(['B3', 'B11']);
  
  // RSEI (same logic as yours)
  var rsei = ndvi
    .add(wet)
    .subtract(ndbi)
    .unitScale(-1, 1)
    .rename('RSEI');
  
  return img.addBands([arvi, rsei]);
};

// Apply function
var s2_with_indices = s2_col.map(addIndices);

// ==========================
// VISUAL (Median Image)
// ==========================
var median_img = s2_with_indices.median().clip(geometry);

Map.addLayer(median_img.select('ARVI'),
  {min: -0.5, max: 0.8, palette: ['red','yellow','green']},
  'ARVI (2016)');

Map.addLayer(median_img.select('RSEI'),
  {min: 0, max: 1, palette: ['red','yellow','green']},
  'RSEI (2016)');

// ==========================
// TIME SERIES (MONTHLY)
// ==========================

// Create monthly composites
var months = ee.List.sequence(1, 12);

var monthly = ee.ImageCollection.fromImages(
  months.map(function(m) {
    var start = ee.Date.fromYMD(2016, m, 1);
    var end = start.advance(1, 'month');
    
    var img = s2_with_indices
      .filterDate(start, end)
      .median()
      .set('month', m)
      .set('system:time_start', start.millis());
    
    return img;
  })
);

// ==========================
// CHART: ARVI
// ==========================
var arvi_chart = ui.Chart.image.series({
  imageCollection: monthly.select('ARVI'),
  region: geometry,
  reducer: ee.Reducer.mean(),
  scale: 10
}).setOptions({
  title: 'ARVI Time Series (2016)',
  vAxis: {title: 'ARVI'},
  hAxis: {title: 'Month'},
  lineWidth: 2,
  pointSize: 4
});

print(arvi_chart);

// ==========================
// CHART: RSEI
// ==========================
var rsei_chart = ui.Chart.image.series({
  imageCollection: monthly.select('RSEI'),
  region: geometry,
  reducer: ee.Reducer.mean(),
  scale: 10
}).setOptions({
  title: 'RSEI Time Series (2016)',
  vAxis: {title: 'RSEI'},
  hAxis: {title: 'Month'},
  lineWidth: 2,
  pointSize: 4
});

print(rsei_chart);