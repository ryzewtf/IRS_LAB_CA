var AOI = geometry; // your manually drawn Punjab AOI


// ── 1. CLOUD MASKING FUNCTIONS ───────────────────────────────

// S2 SR Harmonized — QA60 is always present here
function maskS2Clouds(image) {
  var qa = image.select('QA60');
  var cloudBitMask  = 1 << 10;
  var cirrusBitMask = 1 << 11;
  var mask = qa.bitwiseAnd(cloudBitMask).eq(0)
               .and(qa.bitwiseAnd(cirrusBitMask).eq(0));
  // SR collection is already scaled 0–10000 → divide to get 0–1 reflectance
  return image.updateMask(mask)
              .divide(10000)
              .copyProperties(image, ['system:time_start']);
}

// Hyperion: DN > 0 validity mask, scale by 0.01
function maskHyperion(image) {
  var validMask = image.gt(0).reduce(ee.Reducer.min());
  return image.updateMask(validMask)
              .multiply(0.01)
              .copyProperties(image, ['system:time_start']);
}


// ── 2. LOAD SENTINEL-2 SR HARMONIZED ─────────────────────────
// Using S2_SR_HARMONIZED — has consistent QA60 across 2015–2017
// Note: SR data starts from 2017-03-28; for 2015–2016 you may have
// fewer SR scenes. If coverage is thin, also load S2_HARMONIZED (L1C)
// with the fallback cloud mask below.

var S2 = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(AOI)
  .filterDate('2015-06-28', '2017-12-31')
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 20))
  .map(maskS2Clouds);

print('S2 SR image count:', S2.size());

// ── FALLBACK: If S2 SR count is very low for 2015–2016,
//    uncomment this block which handles L1C with a safe cloud mask
//    that works even when QA60 is missing (uses MSK_CLASSI bands)

function maskS2Clouds_L1C(image) {
  var bandNames = image.bandNames();
  var hasQA60 = bandNames.contains('QA60');

  // Path A: QA60 present (most L1C scenes post mid-2016)
  var maskQA = image.select('QA60')
    .bitwiseAnd(1 << 10).eq(0)
    .and(image.select('QA60').bitwiseAnd(1 << 11).eq(0));

  // Path B: Use MSK_CLASSI bands (early 2015–2016 L1C scenes)
  var maskMSK = image.select('MSK_CLASSI_OPAQUE').eq(0)
                     .and(image.select('MSK_CLASSI_CIRRUS').eq(0));

  var mask = ee.Algorithms.If(hasQA60, maskQA, maskMSK);
  return image.updateMask(ee.Image(mask))
              .divide(10000)
              .copyProperties(image, ['system:time_start']);
}

var S2_L1C = ee.ImageCollection('COPERNICUS/S2_HARMONIZED')
  .filterBounds(AOI)
  .filterDate('2015-06-28', '2016-12-31')
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 20))
  .map(maskS2Clouds_L1C);

// Merge L1C (2015–2016) + SR (2017)
var S2_SR_2017 = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(AOI)
  .filterDate('2017-01-01', '2017-12-31')
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 20))
  .map(maskS2Clouds);

var S2 = S2_L1C.merge(S2_SR_2017);
print('Merged S2 image count:', S2.size());

// Annual composites
var s2_2015 = S2.filterDate('2015-01-01', '2015-12-31').median().clip(AOI);
var s2_2016 = S2.filterDate('2016-01-01', '2016-12-31').median().clip(AOI);
var s2_2017 = S2.filterDate('2017-01-01', '2017-12-31').median().clip(AOI);

// Seasonal — Kharif (Jun–Oct)
var s2_2015_kharif = S2.filterDate('2015-06-01', '2015-10-31').median().clip(AOI);
var s2_2016_kharif = S2.filterDate('2016-06-01', '2016-10-31').median().clip(AOI);
var s2_2017_kharif = S2.filterDate('2017-06-01', '2017-10-31').median().clip(AOI);

// Seasonal — Rabi (Nov–Mar)
var s2_2016_rabi = S2.filterDate('2015-11-01', '2016-03-31').median().clip(AOI);
var s2_2017_rabi = S2.filterDate('2016-11-01', '2017-03-31').median().clip(AOI);


// ── 3. LOAD EO-1 HYPERION (corrected band names) ─────────────
var HYP = ee.ImageCollection('EO1/HYPERION')
  .filterBounds(AOI)
  .filterDate('2015-01-01', '2017-03-30')
  .map(maskHyperion);

print('Hyperion image count:', HYP.size());

var hyp_composite = HYP.median().clip(AOI);

// Print available Hyperion bands to confirm what your AOI has
print('Hyperion available bands:', hyp_composite.bandNames());


// ── 4. INDEX FUNCTIONS ────────────────────────────────────────

// ── ARI Sentinel-2 ───────────────────────────────────────────
// ARI = (1/Green) - (1/RedEdge)
// S2: (1/B3) - (1/B5)
function computeARI_S2(image) {
  var green   = image.select('B3');
  var redEdge = image.select('B5');

  var ari = image.expression(
    '(1 / (g + 0.0001)) - (1 / (re + 0.0001))',
    {
      g: green,
      re: redEdge
    }
  ).rename('ARI_S2');

  return image.addBands(ari);
}

// ── ARI Hyperion (FIXED zero-padded band names) ───────────────
// B020 ≈ 528nm (Green surrogate), B042 ≈ 742nm (Red Edge surrogate)
// NOTE: B058–B076 are EXCLUDED from GEE assets — do not use B058/B064
// For WBI we substitute B057 (~902nm) / B077 is excluded too → use B050
function computeARI_Hyperion(image) {
  var green   = image.select('B020');   // ~528nm — was wrongly 'B20'
  var redEdge = image.select('B042');   // ~742nm — was wrongly 'B42'
  return image.addBands(
    green.pow(-1).subtract(redEdge.pow(-1)).rename('ARI_HYP')
  );
}


// ── SAVI ─────────────────────────────────────────────────────
// SAVI = [(NIR - Red) / (NIR + Red + L)] * (1 + L),  L=0.5
function computeSAVI(image) {
  var nir = image.select('B8');
  var red = image.select('B4');
  var L   = 0.5;
  return image.addBands(
    nir.subtract(red)
       .divide(nir.add(red).add(L))
       .multiply(1 + L)
       .rename('SAVI')
  );
}

// ── MSAVI ────────────────────────────────────────────────────
// MSAVI = [2*NIR + 1 - sqrt((2*NIR+1)² - 8*(NIR-Red))] / 2
function computeMSAVI(image) {
  var nir  = image.select('B8');
  var red  = image.select('B4');
  var term1    = nir.multiply(2).add(1);           // 2*NIR + 1
  var sqrtTerm = term1.pow(2)
                      .subtract(nir.subtract(red).multiply(8))
                      .sqrt();                     // sqrt((2N+1)²-8(N-R))
  return image.addBands(
    term1.subtract(sqrtTerm).divide(2).rename('MSAVI')
  );
}

// ── TSAVI (Punjab-calibrated) ─────────────────────────────────
// s=0.45, a=0.05, X=0.10  (sandy-loam, low OM, alkaline Punjab soils)
function computeTSAVI(image) {
  var nir = image.select('B8');
  var red = image.select('B4');
  var s = 0.45, a = 0.05, X = 0.10;
  var numerator   = nir.subtract(red.multiply(s)).subtract(a).multiply(s);
  var denominator = nir.multiply(a)
                       .add(red)
                       .subtract(a * s)
                       .add(X * (1 + s * s));
  return image.addBands(
    numerator.divide(denominator).rename('TSAVI')
  );
}

// Apply all indices to a single image
function addAllIndices(image) {
  image = computeARI_S2(image);
  image = computeSAVI(image);
  image = computeMSAVI(image);
  image = computeTSAVI(image);
  return image;
}


// ── 5. APPLY TO COMPOSITES ────────────────────────────────────

var s2_2015_idx    = addAllIndices(s2_2015);
var s2_2016_idx    = addAllIndices(s2_2016);
var s2_2017_idx    = addAllIndices(s2_2017);

var s2_2015k_idx   = addAllIndices(s2_2015_kharif);
var s2_2016k_idx   = addAllIndices(s2_2016_kharif);
var s2_2017k_idx   = addAllIndices(s2_2017_kharif);

var s2_2016r_idx   = addAllIndices(s2_2016_rabi);
var s2_2017r_idx   = addAllIndices(s2_2017_rabi);

// Hyperion ARI (only if HYP has scenes over your AOI)
var hyp_ari = computeARI_Hyperion(hyp_composite);


// ── 6. VIZ PARAMS ────────────────────────────────────────────

var ariVis  = { min: -0.1, max: 0.5,
  palette: ['#2b83ba','#abdda4','#ffffbf','#fdae61','#d7191c'] };
var saviVis = { min: -0.1, max: 0.8,
  palette: ['#d73027','#fc8d59','#fee08b','#d9ef8b','#91cf60','#1a9850'] };
var msaviVis= { min: -0.1, max: 0.8,
  palette: ['#d73027','#fc8d59','#fee08b','#d9ef8b','#91cf60','#1a9850'] };
var tsaviVis= { min: 0.0,  max: 0.6,
  palette: ['#8c510a','#d8b365','#f6e8c3','#c7eae5','#5ab4ac','#01665e'] };


// ── 7. MAP LAYERS ─────────────────────────────────────────────

Map.centerObject(AOI, 9);
Map.addLayer(AOI, {color:'ffffff', fillColor:'00000000'}, 'Punjab AOI');

// 2016 Annual
Map.addLayer(s2_2016_idx.select('ARI_S2'),  ariVis,   'ARI S2 — 2016 Annual');
Map.addLayer(s2_2016_idx.select('SAVI'),    saviVis,  'SAVI — 2016 Annual');
Map.addLayer(s2_2016_idx.select('MSAVI'),   msaviVis, 'MSAVI — 2016 Annual');
Map.addLayer(s2_2016_idx.select('TSAVI'),   tsaviVis, 'TSAVI — 2016 Annual');

// Kharif 2016 (peak crop)
Map.addLayer(s2_2016k_idx.select('ARI_S2'), ariVis,   'ARI S2 — Kharif 2016', false);
Map.addLayer(s2_2016k_idx.select('SAVI'),   saviVis,  'SAVI — Kharif 2016',   false);
Map.addLayer(s2_2016k_idx.select('MSAVI'),  msaviVis, 'MSAVI — Kharif 2016',  false);
Map.addLayer(s2_2016k_idx.select('TSAVI'),  tsaviVis, 'TSAVI — Kharif 2016',  false);

// Rabi 2017 (winter crop)
Map.addLayer(s2_2017r_idx.select('SAVI'),   saviVis,  'SAVI — Rabi 2017',     false);
Map.addLayer(s2_2017r_idx.select('TSAVI'),  tsaviVis, 'TSAVI — Rabi 2017',    false);

// Hyperion ARI
Map.addLayer(hyp_ari.select('ARI_HYP'), ariVis, 'ARI Hyperion — 2015–2017', false);

// True colour reference
Map.addLayer(s2_2016.select(['B4','B3','B2']),
             {min:0, max:0.3}, 'S2 True Colour 2016', false);


// ── 8. TIME-SERIES CHARTS ─────────────────────────────────────

var S2_SAVI  = S2.map(function(img){ return computeSAVI(img).select('SAVI'); });
var S2_MSAVI = S2.map(function(img){ return computeMSAVI(img).select('MSAVI'); });
var S2_ARI   = S2.map(function(img){ return computeARI_S2(img).select('ARI_S2'); });
var S2_TSAVI = S2.map(function(img){ return computeTSAVI(img).select('TSAVI'); });

var chartOptions = function(title, yLabel, color) {
  return {
    title: title,
    hAxis: {title: 'Date'},
    vAxis: {title: yLabel},
    lineWidth: 2, pointSize: 3,
    colors: [color]
  };
};

print(ui.Chart.image.series({
  imageCollection: S2_SAVI, region: AOI,
  reducer: ee.Reducer.mean(), scale: 20,
  xProperty: 'system:time_start'
}).setChartType('LineChart')
  .setOptions(chartOptions('SAVI Time Series — Punjab 2015–2017','SAVI','#1a9850')));

print(ui.Chart.image.series({
  imageCollection: S2_MSAVI, region: AOI,
  reducer: ee.Reducer.mean(), scale: 20,
  xProperty: 'system:time_start'
}).setChartType('LineChart')
  .setOptions(chartOptions('MSAVI Time Series — Punjab 2015–2017','MSAVI','#4dac26')));

print(ui.Chart.image.series({
  imageCollection: S2_ARI, region: AOI,
  reducer: ee.Reducer.mean(), scale: 20,
  xProperty: 'system:time_start'
}).setChartType('LineChart')
  .setOptions(chartOptions('ARI Time Series — Punjab 2015–2017','ARI','#d01c8b')));

print(ui.Chart.image.series({
  imageCollection: S2_TSAVI, region: AOI,
  reducer: ee.Reducer.mean(), scale: 20,
  xProperty: 'system:time_start'
}).setChartType('LineChart')
  .setOptions(chartOptions('TSAVI Time Series — Punjab 2015–2017','TSAVI','#8c510a')));


// ── 9. ZONAL STATS ────────────────────────────────────────────

var years      = ['2015','2016','2017'];
var composites = [s2_2015_idx, s2_2016_idx, s2_2017_idx];

composites.forEach(function(comp, i) {
  print('Zonal stats — ' + years[i],
    comp.select(['ARI_S2','SAVI','MSAVI','TSAVI']).reduceRegion({
      reducer: ee.Reducer.mean()
                 .combine(ee.Reducer.stdDev(), null, true)
                 .combine(ee.Reducer.minMax(),  null, true),
      geometry: AOI,
      scale: 20,
      maxPixels: 1e10
    })
  );
});


// ── 10. EXPORTS ───────────────────────────────────────────────

['SAVI','MSAVI','TSAVI','ARI_S2'].forEach(function(idx) {
  Export.image.toDrive({
    image: s2_2016_idx.select(idx),
    description: idx + '_Punjab_2016_Annual',
    folder: 'GEE_Agriculture',
    fileNamePrefix: idx + '_Punjab_2016',
    region: AOI,
    scale: 20,
    crs: 'EPSG:32643',
    maxPixels: 1e10
  });
});