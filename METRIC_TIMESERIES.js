// Author: James Wang
// Email: jcw4698@gmail.com
// Date: 2026-04-08

var table = ee.FeatureCollection("projects/geog405/assets/PP_Post_Resto");

// ============================================
// Dataset Bands
// ============================================

// Surface Reflectance bands, more info @  
// https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC08_C02_T1_L2
var L8 = {
  'AEROSOL': 'SR_B1',
  'BLUE' : 'SR_B2',
  'GREEN' : 'SR_B3',
  'RED' : 'SR_B4',
  'NIR' : 'SR_B5',
  'SWIR1' : 'SR_B6', // shortwave IR 1
  'SWIR2' : 'SR_B7', // shortwave IR 2
  'QA' : 'QA_PIXEL', // Pixel quality attributes generated from the CFMASK algorithm.
  'QA_BITMASK' : 'QA_RADSAT' // QA_PIXEL bitmask
}


// ============================================
// Load Vegetation Records
// ============================================

// Standardize the data
table = table.map(
  function (feature) {
    var date = ee.Date(feature.get('DATE'));
    return feature.set({
      'system:time_start' : date.millis(),  // for date filter purposes
      'DATE' : date                         // standardize field name
    });
  }
);

var records = table.distinct('site_parcel');
print("Unique Parcels: ", records.size());

// Set area of interest and center map
var studyAOI = table.geometry().buffer(100).bounds();

// ==================================
// Load Datasets
// ==================================
function prep_c2sr_l4l5l7 (image) {
  var opticalBands = image.select('SR_B.').multiply(0.0000275).add(-0.2);
  var thermalBands = image.select('ST_B.*').multiply(0.00341802).add(149.0);
  
  var scaled = opticalBands.addBands(thermalBands).select(
      ['SR_B1', 'SR_B2', 'SR_B3', 'SR_B4', 'SR_B5', 'SR_B7', 'ST_B6'],
      ['BLUE', 'GREEN', 'RED', 'NIR', 'SWIR1', 'SWIR2', 'THERMAL']
  );
  // Select cloud free land and water pixels.
  var qa = image.select(['QA_PIXEL']);
  // Clear if bits 0-5 are zero.
  var mask1 = qa.bitwiseAnd(parseInt('111111', 2)).eq(0);
  // Good snow/shadow/cloud confidence if bits 8-13 are equal to 010101.
  var mask2 = qa.rightShift(8).bitwiseAnd(parseInt('111111', 2)).eq(parseInt('010101', 2));

  // Remove pixels marked as saturated or out of range.
  var mask3 = image.select('QA_RADSAT').eq(0);
  var mask4 = opticalBands.reduce(ee.Reducer.min()).gt(0);
  var mask5 = opticalBands.reduce(ee.Reducer.max()).lt(1);
  // Mark hazy pixels using empirical AOD threshold.
  var mask6 = image.select('SR_ATMOS_OPACITY').unmask(-1).lt(300);

  // Put the new bands back into the original image container and mask them.
  return (
      image.select()
      .addBands(scaled)
      .updateMask(mask1.and(mask2).and(mask3).and(mask4).and(mask5).and(mask6))
  );
}

function prepare_c2sr_l8l9 (image) {
  var opticalBands = image.select('SR_B.').multiply(0.0000275).add(-0.2);
  var thermalBands = image.select('ST_B.*').multiply(0.00341802).add(149.0);
  
  var scaled = opticalBands.addBands(thermalBands).select(
      ['SR_B2', 'SR_B3', 'SR_B4', 'SR_B5', 'SR_B6', 'SR_B7', 'ST_B10'],
      ['BLUE', 'GREEN', 'RED', 'NIR', 'SWIR1', 'SWIR2', 'THERMAL']
  );
  
  // Select cloud free land and water pixels.
  var qa = image.select(['QA_PIXEL']);
  // Clear if bits 0-5 are zero.
  var mask1 = qa.bitwiseAnd(parseInt('111111', 2)).eq(0);
  // Good snow/shadow/cloud confidence if bits 8-13 are equal to 010101.
  var mask2 = qa.rightShift(8).bitwiseAnd(parseInt('11111111', 2)).eq(parseInt('01010101', 2));

  // Remove pixels marked as saturated or out of range.
  var mask3 = image.select('QA_RADSAT').eq(0);
  var mask4 = opticalBands.reduce(ee.Reducer.min()).gt(0);
  var mask5 = opticalBands.reduce(ee.Reducer.max()).lt(1);
  
  // Remove high aerosol pixels (bits 6-7 == 11).
  var mask6 = image.select(['SR_QA_AEROSOL'])
                   .rightShift(6)
                   .neq(parseInt('11', 2))

  // Put the new bands back into the original image container and mask them.
  return (
      image.select()
      .addBands(scaled)
      .updateMask(mask1.and(mask2).and(mask3).and(mask4).and(mask5).and(mask6))
  );
}


function getLandsatComposite () {
  // original landsat composite source code:
  // https://github.com/google/earthengine-catalog/blob/main/pipelines/landsat.py
  
  var l4 = ee.ImageCollection('LANDSAT/LT04/C02/T1_L2')
              .filter('WRS_ROW < 122')  // Remove night-time images.
              .map(prep_c2sr_l4l5l7);
  var l5 = ee.ImageCollection('LANDSAT/LT05/C02/T1_L2')
              .filter('WRS_ROW < 122')  // Remove night-time images.
              .map(prep_c2sr_l4l5l7);
  var l7 = ee.ImageCollection('LANDSAT/LE07/C02/T1_L2')
              .filter('WRS_ROW < 122')  // Remove night-time images.
              .map(prep_c2sr_l4l5l7);
  var l8 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
              // # Images before May 1 had some pointing issues.
              .filterDate('2013-05-01', '2099-01-01')
              .filter(ee.Filter.neq('NADIR_OFFNADIR', 'OFFNADIR'))
              .filter('WRS_ROW < 122')  // Remove night-time images.
              .map(prepare_c2sr_l8l9);
  var l9 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
              // # Images before May 1 had some pointing issues.
              .filterDate('2013-05-01', '2099-01-01')
              .filter(ee.Filter.neq('NADIR_OFFNADIR', 'OFFNADIR'))
              .filter('WRS_ROW < 122')  // Remove night-time images.
              .map(prepare_c2sr_l8l9);

  return l4.merge(l5).merge(l7).merge(l8).merge(l9);
}

var LST_SF = getLandsatComposite().filterBounds(studyAOI);


// ==================================
// Metric Caclulators
// ==================================

function calculateMetrics (image) {
  /**
   * By using pre-defined band dictionaries, do not need to
   * create different functions for the different datasets
   */
  // normalized difference vegetation index
  var ndvi = image.normalizedDifference(['NIR', 'RED']).rename('NDVI');
  // enhanced vegetation index
  var evi = image.expression(
      '2.5 * ((NIR - RED) / (NIR + 6 * RED - 7.5 * BLUE + 1))',
      {
        'NIR' : image.select('NIR'),
        'RED' : image.select('RED'),
        'BLUE': image.select('BLUE')
      }).rename('EVI');
  // soil adjusted vegetation index
  var savi = image.expression(
      '((NIR - RED) / (NIR + RED + 0.5)) * 1.5',
      {
        'NIR' : image.select('NIR'),
        'RED' : image.select('RED'),
      }).rename('SAVI');
  // moisture soil adjusted vegetation index
  var msavi = image.expression(
    '(2 * NIR + 1 - sqrt(pow((2 * NIR + 1), 2) - 8 * (NIR - RED))) / 2', 
    {
      'NIR': image.select('NIR'), 
      'RED': image.select('RED')
    }).rename('MSAVI');
  // moisture stress index
  var msi = image.expression(
    'SWIR / NIR',
    {
      'SWIR' : image.select('SWIR1'),
      'NIR' : image.select('NIR'),
    }).rename('MSI');
    
  // normalized difference water index
  var ndwi = image.normalizedDifference(['GREEN', 'NIR']).rename('NDWI');
  
  // shortwave infrared transformed reflectance
  var str = image.expression(
    'pow((1 - SWIR1), 2) / (2 * SWIR1)',
    {
      'SWIR1' : image.select('SWIR1')
    }).rename('STR');
    
  // tasseled cap greenness
  var tcg = image.expression(
      'BLUE * (-0.2941) + (GREEN * (-0.243)) + (RED * (-0.5424)) + (NIR * 0.7276) + (SWIR1 * 0.0713) + (SWIR2 * (-0.1608))',
      {
        'BLUE' : image.select('BLUE'),
        'GREEN' : image.select('GREEN'),
        'RED' : image.select('RED'),
        'NIR' : image.select('NIR'),
        'SWIR1' : image.select('SWIR1'),
        'SWIR2' : image.select('SWIR2')
      }).rename('TCG');
      
  // normalized moisture difference index
  var NWMI = image.normalizedDifference(['NIR', 'SWIR1']).rename('NWMI');
  var NWMI2 = image.normalizedDifference(['NIR', 'SWIR2']).rename('NWMI2');

  return image.addBands(ndvi)
              .addBands(evi)
              .addBands(savi)
              .addBands(msavi)
              .addBands(msi)
              .addBands(ndwi)
              .addBands(str)
              .addBands(tcg)
              .addBands(NWMI)
              .addBands(NWMI2);
}

// ==================================
// Get Images
// ==================================

function getImages (feature, dataset) {
  var date = ee.Date.fromYMD(feature.get('YEAR'), 8, 1);
  return dataset.filterDate(date, date.advance(60, 'day'));
}

function getL8imgs (feature) {
  return getImages(feature, LST_SF);
}

function getImagery (feature) {
  feature = ee.Feature(feature);
  var plotAOI = feature.geometry().buffer(20);
  var landsat_img = getL8imgs(feature)
                        .median()
                        .clip(plotAOI);
  
  landsat_img = calculateMetrics(landsat_img, L8);
  
  return feature.set({
    'LST' : landsat_img
  });
}

// ==================================
// Get all the years
// ==================================

function itr (feature) {
  var feature = ee.Feature(feature);
  var resto_year = ee.Number(feature.get('YEAR')).subtract(feature.get('YR_POST_RES'));
  var year_list = ee.List.sequence(2000, 2025);
  
  return year_list.map(
    function (year) {
      return ee.Feature(feature.geometry(), {
        'SITE'       : feature.get('SITE'),
        'PARCEL'     : feature.get('PARCELLE'),
        'RESTO_YEAR' : resto_year,
        'YEAR'       : year
      });
  });
}
// ==================================
// Aggregate Metrics
// ==================================

function aggregate_metrics (feature) {
  feature = ee.Feature(feature);
  var plotAOI = feature.geometry().buffer(20);
  
  var LST_img = ee.Image(feature.get('LST'));
  
  var L8_mean = LST_img.reduceRegion({
        reducer: ee.Reducer.mean(),
        geometry: plotAOI,
        scale: 30, // Set an appropriate scale
        maxPixels: 1e12 // Increase maxPixels if needed for large regions
      });
  
  return feature.set({
      'LST_NDVI' : L8_mean.get('NDVI'),
      'LST_EVI' : L8_mean.get('EVI'),
      'LST_SAVI' : L8_mean.get('SAVI'),
      'LST_MSAVI' : L8_mean.get('MSAVI'),
      'LST_MSI' : L8_mean.get('MSI'),
      'LST_NDWI' : L8_mean.get('NDWI'),
      'LST_STR' : L8_mean.get('STR'),
      'LST_TCG' : L8_mean.get('TCG'),
      'LST_NWMI' : L8_mean.get('NWMI'),
      'LST_NWMI2' : L8_mean.get('NWMI2')
    });
}


// ==================================
// Execute Processing
// ==================================

records = ee.List(records.toList(records.size())).map(itr).flatten();
records = records.map(getImagery);
records = records.map(aggregate_metrics);

var output1 = ee.FeatureCollection(records.slice(0, 5000));
var output2 = ee.FeatureCollection(records.slice(5000));


Export.table.toDrive({
  collection : output1
});
Export.table.toDrive({
  collection : output2
});
