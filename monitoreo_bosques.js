// Panel de monitoreo de bosques en el Tolima

var EJECUCION = 'panel';
var LOTE = {
  tipo: 'tabla',
  producto: 'anual',
  unidades: ['V'],
  desde: 2000,
  hasta: 2025,
  carpeta: 'Tesis_Bosques_Tolima'
};

// Procesamiento de imágenes Landsat
var START = 2000;
var END = 2025;
var TOP_SCENES = 5;
var MIN_OBS = 3;
var MIN_PATCH = 12;
var MIN_NDVI_SUM = 0.05;
var VALIDATION_POINTS = 500;
var VALIDATION_SEED = 2026;
var CRS = 'EPSG:32618';
var TRANSFORM = [30, 0, 0, 0, -30, 10000000];
var QUALITY_TRANSFORM = [300, 0, 0, 0, -300, 10000000];
var KERNEL_TRANSFORM = [120, 0, 0, 0, -120, 10000000];
var GRID = ee.Projection(CRS, TRANSFORM);
var PIXEL_HA = ee.Image.pixelArea().divide(10000);
var ASSETS = 'projects/uoftolima2026/assets/';
var STUDY = ee.FeatureCollection(ASSETS + 'UOF_GEE_8_UNIDADES');
var TOLIMA = ee.FeatureCollection(ASSETS + 'TOLIMA');
var UOF = ['I', 'II', 'III', 'IV', 'V', 'VI', 'VII', 'VIII'];
var ZONE_NAMES = {
  ALL: 'Conjunto de las ocho UOF',
  I: 'UOF I · Mariquita–Armero',
  II: 'UOF II · Herveo–Líbano',
  III: 'UOF III · Santa Isabel–Anzoátegui',
  IV: 'UOF IV · Venadillo–Alvarado',
  V: 'UOF V · Cajamarca–Ibagué',
  VI: 'UOF VI · Icononzo–Villarrica',
  VII: 'UOF VII · San Antonio–Chaparral',
  VIII: 'UOF VIII · Rioblanco–Planadas'
};
var THRESHOLD = {I: 0.69, II: 0.64, III: 0.64, IV: 0.70, V: 0.64, VI: 0.64, VII: 0.65, VIII: 0.64};
var RADIUS = {I: 2500, II: 2000, III: 2000, IV: 2000, V: 2500, VI: 2500, VII: 3000, VIII: 3000};
var REFERENCE_YEARS = [2000, 2005, 2010, 2015, 2020];
var SENSORS = {
  L5: {id: 'LANDSAT/LT05/C02/T1_L2', first: 2000, last: 2012, bands: ['SR_B3', 'SR_B4'], priority: 2},
  L7: {id: 'LANDSAT/LE07/C02/T1_L2', first: 2000, last: 2024, bands: ['SR_B3', 'SR_B4'], priority: 1},
  L8: {id: 'LANDSAT/LC08/C02/T1_L2', first: 2013, last: END, bands: ['SR_B4', 'SR_B5'], priority: 3},
  L9: {id: 'LANDSAT/LC09/C02/T1_L2', first: 2021, last: END, bands: ['SR_B4', 'SR_B5'], priority: 4}
};
var zones = {};
var annualProducts = {};
var coreResults = {};
var pairProducts = {};
var changeProducts = {};
var hotspotProducts = {};
var validationProducts = {};

function regionFor(code) {
  if (!zones[code]) {
    var features = code === 'ALL' ? STUDY : STUDY.filter(ee.Filter.eq('cod', code));
    zones[code] = features.geometry(1);
  }
  return zones[code];
}

function statistic(image, reducer, geom, transform) {
  return image.reduceRegion({
    reducer: reducer, geometry: geom, crs: CRS, crsTransform: transform,
    maxPixels: 1e9, tileScale: 4
  });
}

function numberOrZero(dictionary, key) {
  var value = ee.Dictionary(dictionary).get(key, 0);
  return ee.Number(ee.Algorithms.If(value, value, 0));
}

function optionalValue(dictionary, key) {
  var data = ee.Dictionary(dictionary);
  return ee.Algorithms.If(data.contains(key), data.get(key), null);
}

function ratio(numerator, denominator, multiplier) {
  var den = ee.Number(denominator);
  return ee.Algorithms.If(den.gt(0), ee.Number(numerator).divide(den.max(1e-12)).multiply(multiplier), null);
}

function qaMask(image) {
  return image.select('QA_PIXEL').bitwiseAnd(63).eq(0)
    .and(image.select('QA_RADSAT').eq(0));
}

function sceneNDVI(image, sensor) {
  var sr = image.select(sensor.bands, ['RED', 'NIR']).multiply(0.0000275).subtract(0.2);
  var red = sr.select('RED');
  var nir = sr.select('NIR');
  var sum = nir.add(red);
  var ndvi = nir.subtract(red).divide(sum);
  return ndvi.rename('NDVI').updateMask(qaMask(image))
    .updateMask(sum.gt(MIN_NDVI_SUM).and(ndvi.gte(-1)).and(ndvi.lte(1))).toFloat();
}

function scoreSensor(key, year, geom) {
  var sensor = SENSORS[key];
  var raw = ee.ImageCollection(sensor.id).filterBounds(geom)
    .filterDate(ee.Date.fromYMD(year, 1, 1), ee.Date.fromYMD(year + 1, 1, 1)).sort('system:index');
  var count = raw.size();
  var qualityImages = raw.map(function(img) {
    return qaMask(img).unmask(0, false).clip(geom).rename('valid')
      .set('system:index', img.get('system:index'));
  });
  var scores = ee.Dictionary(ee.Algorithms.If(count.gt(0),
    statistic(qualityImages.toBands(), ee.Reducer.mean(), geom, QUALITY_TRANSFORM), ee.Dictionary({})));
  var ranked = raw.map(function(img) {
    var id = ee.String(img.get('system:index'));
    var share = numberOrZero(scores, id.cat('_valid'));
    var cloud = ee.Number(img.get('CLOUD_COVER'));
    cloud = ee.Number(ee.Algorithms.If(cloud.gte(0), cloud, 101));
    var day = img.date().getRelative('day', 'year');
    var rank = share.multiply(1e6).subtract(cloud.multiply(0.01)).subtract(ee.Number(day).multiply(1e-7));
    return sceneNDVI(img, sensor).set({sensor: key, scene_id: id, quality: share, rank: rank});
  }).sort('rank', false).limit(TOP_SCENES);
  var mean = ee.Number(ee.Algorithms.If(count.gt(0), ranked.aggregate_mean('quality'), -1));
  return {
    images: ranked, candidates: count,
    summary: ee.Feature(null, {sensor: key, quality: mean, count: count,
      rank: mean.multiply(1e6).add(sensor.priority * 1e-6)})
  };
}

function chooseScenes(year, geom) {
  var images = ee.ImageCollection([]);
  var summaries = [];
  var totalCandidates = ee.Number(0);
  Object.keys(SENSORS).forEach(function(key) {
    var s = SENSORS[key];
    if (year < s.first || year > s.last) return;
    var scored = scoreSensor(key, year, geom);
    images = images.merge(scored.images);
    summaries.push(scored.summary);
    totalCandidates = totalCandidates.add(scored.candidates);
  });
  var best = ee.Feature(ee.FeatureCollection(summaries).sort('rank', false).first());
  var selected = images.filter(ee.Filter.eq('sensor', best.get('sensor'))).sort('rank', false);
  return {
    images: selected, count: selected.size(), sensor: best.get('sensor'),
    quality: best.get('quality'), candidates: totalCandidates,
    sensorCandidates: best.get('count'), ids: selected.aggregate_array('scene_id')
  };
}

function filterPatches(binary) {
  var forest = binary.eq(1).selfMask().connectedPixelCount(MIN_PATCH, true);
  var nonforest = binary.eq(0).selfMask().connectedPixelCount(MIN_PATCH, true);
  return binary.where(binary.eq(1).and(forest.lt(MIN_PATCH).unmask(0)), 0)
    .where(binary.eq(0).and(nonforest.lt(MIN_PATCH).unmask(0)), 1).toByte();
}

function annualProduct(year, code) {
  var key = code + '_' + year;
  if (annualProducts[key]) return annualProducts[key];
  var geom = regionFor(code);
  var result;
  if (code === 'ALL') {
    var parts = UOF.map(function(unit) { return annualProduct(year, unit); });
    function mosaic(field) {
      return ee.ImageCollection.fromImages(parts.map(function(p) { return p[field]; }))
        .mosaic().setDefaultProjection(GRID).clip(geom);
    }
    result = {ndvi: mosaic('ndvi'), nobs: mosaic('nobs'), cover: mosaic('cover')};
  } else {
    var chosen = chooseScenes(year, geom);
    var empty = ee.Image(0).toFloat().rename('NDVI').selfMask().setDefaultProjection(GRID);
    var stack = chosen.images.merge(ee.ImageCollection.fromImages([empty]));
    var nobs = stack.count().unmask(0, false).rename('NOBS').toByte()
      .setDefaultProjection(GRID).clip(geom);
    var ndvi = stack.median().rename('NDVI').setDefaultProjection(GRID)
      .updateMask(nobs.gte(MIN_OBS)).clip(geom).toFloat();
    var cover = filterPatches(ndvi.gte(THRESHOLD[code]).rename('CLASS').reproject(GRID)).clip(geom);
    result = {ndvi: ndvi, nobs: nobs, cover: cover, scenes: chosen};
  }
  annualProducts[key] = result;
  return result;
}

function coverageMap(product, geom) {
  return product.cover.unmask(2, false).rename('COBERTURA').clip(geom);
}

function areaSums(masks, geom, transform) {
  return statistic(masks.multiply(PIXEL_HA), ee.Reducer.sum(), geom, transform);
}

function annualStats(year, code) {
  var key = code + '_' + year;
  if (coreResults[key]) return coreResults[key];
  var geom = regionFor(code);
  var product = annualProduct(year, code);
  var cover = coverageMap(product, geom);
  var areas = areaSums(cover.eq(1).rename('forest').addBands(cover.eq(0).rename('nonforest'))
    .addBands(cover.eq(2).rename('unknown')), geom, TRANSFORM);
  var forest = numberOrZero(areas, 'forest');
  var nonforest = numberOrZero(areas, 'nonforest');
  var unknown = numberOrZero(areas, 'unknown');
  var valid = forest.add(nonforest);
  var total = valid.add(unknown);
  var vegetation = statistic(product.ndvi.addBands(product.nobs),
    ee.Reducer.median().combine({reducer2: ee.Reducer.mean(), sharedInputs: true}), geom, TRANSFORM);
  var chosen = product.scenes;
  var stats = ee.Dictionary({
    year: year, uof: code, area_ha: total, forest_ha: forest,
    nonforest_ha: nonforest, nodata_ha: unknown, valid_ha: valid,
    forest_pct: ratio(forest, total, 100), nonforest_pct: ratio(nonforest, total, 100),
    nodata_pct: ratio(unknown, total, 100), valid_pct: ratio(valid, total, 100),
    ndvi_median: optionalValue(vegetation, 'NDVI_median'), nobs_mean: optionalValue(vegetation, 'NOBS_mean'),
    threshold: code === 'ALL' ? null : THRESHOLD[code],
    sensor: chosen ? chosen.sensor : 'Por UOF',
    scenes: chosen ? chosen.count : null,
    candidates: chosen ? chosen.candidates : null,
    sensor_candidates: chosen ? chosen.sensorCandidates : null,
    scene_quality_pct: chosen ? ee.Algorithms.If(ee.Number(chosen.quality).gte(0), ee.Number(chosen.quality).multiply(100), null) : null,
    scene_ids: chosen ? chosen.ids.join('|') : null
  });
  coreResults[key] = stats;
  return stats;
}

function pairProduct(first, last, code) {
  var key = code + '_' + first + '_' + last;
  if (pairProducts[key]) return pairProducts[key];
  var geom = regionFor(code);
  var firstCover = annualProduct(first, code).cover;
  var lastCover = annualProduct(last, code).cover;
  var common = firstCover.mask().and(lastCover.mask()).selfMask().rename('common');
  var firstForest = firstCover.eq(1).updateMask(common).rename('a1');
  var lastForest = lastCover.eq(1).updateMask(common).rename('a2');
  var firstNonforest = firstCover.eq(0).updateMask(common).rename('n1');
  var loss = firstForest.and(lastForest.not()).rename('loss');
  var gain = firstNonforest.and(lastForest).rename('gain');
  var d = areaSums(ee.Image.cat([firstForest, lastForest, firstNonforest, loss, gain, common]), geom, TRANSFORM);
  var area = numberOrZero(d, 'common');
  var a1 = numberOrZero(d, 'a1');
  var a2 = numberOrZero(d, 'a2');
  var lost = numberOrZero(d, 'loss');
  var gained = numberOrZero(d, 'gain');
  var rateValid = a1.gt(0).and(a2.gt(0));
  var rate = a2.max(1e-12).divide(a1.max(1e-12)).log().multiply(100 / (last - first));
  var stats = ee.Dictionary({
    first: first, last: last, uof: code, common_ha: area,
    a1_ha: ee.Algorithms.If(area.gt(0), a1, null),
    a2_ha: ee.Algorithms.If(area.gt(0), a2, null),
    net_ha: ee.Algorithms.If(area.gt(0), a2.subtract(a1), null),
    loss_ha: ee.Algorithms.If(area.gt(0), lost, null),
    gain_ha: ee.Algorithms.If(area.gt(0), gained, null),
    loss_pct: ratio(lost, a1, 100), gain_pct: ratio(gained, numberOrZero(d, 'n1'), 100),
    signed_rate_pct: ee.Algorithms.If(rateValid, rate, null),
    deforestation_pct: ee.Algorithms.If(rateValid.and(rate.lt(0)), rate.multiply(-1), null)
  });
  pairProducts[key] = {stats: stats, loss: loss, gain: gain};
  return pairProducts[key];
}

function confirmedChange(year, code) {
  if (year <= START || year >= END) return null;
  var key = code + '_' + year;
  if (changeProducts[key]) return changeProducts[key];
  var geom = regionFor(code);
  var prev = annualProduct(year - 1, code).cover;
  var now = annualProduct(year, code).cover;
  var next = annualProduct(year + 1, code).cover;
  var common = prev.mask().and(now.mask()).and(next.mask()).selfMask().rename('common');
  var forestBefore = prev.eq(1).updateMask(common).rename('a1');
  var nonforestBefore = prev.eq(0).updateMask(common).rename('n1');
  var loss = forestBefore.and(now.eq(0)).and(next.eq(0)).rename('loss');
  var gain = nonforestBefore.and(now.eq(1)).and(next.eq(1)).rename('gain');
  var d = areaSums(ee.Image.cat([loss, gain, forestBefore, nonforestBefore, common]), geom, TRANSFORM);
  var ha = numberOrZero(d, 'common');
  var lost = numberOrZero(d, 'loss');
  var gained = numberOrZero(d, 'gain');
  var stats = ee.Dictionary({
    common_ha: ha, loss_ha: ee.Algorithms.If(ha.gt(0), lost, null),
    gain_ha: ee.Algorithms.If(ha.gt(0), gained, null),
    loss_pct: ratio(lost, numberOrZero(d, 'a1'), 100),
    gain_pct: ratio(gained, numberOrZero(d, 'n1'), 100)
  });
  changeProducts[key] = {stats: stats, loss: loss, gain: gain, common: common};
  return changeProducts[key];
}

function annualRecord(year, code) {
  var validChange = year > START && year < END;
  return ee.Dictionary({
    core: annualStats(year, code),
    pair: year > START ? pairProduct(year - 1, year, code).stats : null,
    change: validChange ? confirmedChange(year, code).stats : null
  });
}

function persistenceProduct(first, last, code) {
  var years = [];
  for (var year = first; year <= last; year++) {
    years.push(annualProduct(year, code).cover.rename('FOREST'));
  }
  var covers = ee.ImageCollection.fromImages(years);
  var valid = covers.count().unmask(0, false).rename('ANIOS_VALIDOS')
    .setDefaultProjection(GRID).clip(regionFor(code));
  var fraction = covers.sum().divide(valid.max(1)).updateMask(valid.gt(0))
    .rename('PERSISTENCIA').setDefaultProjection(GRID);
  return fraction.addBands(valid.toFloat());
}

function rawHotspot(year, code) {
  var geom = regionFor(code);
  var change = confirmedChange(year, code);
  var lossArea = change.loss.unmask(0, false).setDefaultProjection(GRID).multiply(PIXEL_HA);
  var coarse = lossArea.reduceResolution({reducer: ee.Reducer.sum(), maxPixels: 64})
    .multiply(16).reproject({crs: CRS, crsTransform: KERNEL_TRANSFORM});
  return coarse.convolve(ee.Kernel.gaussian({
    radius: RADIUS[code], sigma: RADIUS[code] / 3, units: 'meters', normalize: false
  })).rename('raw').clip(geom);
}

function hotspotProduct(year, code) {
  var key = code + '_' + year;
  if (hotspotProducts[key]) return hotspotProducts[key];
  var geom = regionFor(code);
  var change = confirmedChange(year, code);
  var raw = code === 'ALL'
    ? ee.ImageCollection.fromImages(UOF.map(function(unit) { return rawHotspot(year, unit); }))
      .mosaic().setDefaultProjection(CRS, KERNEL_TRANSFORM).clip(geom)
    : rawHotspot(year, code);
  var max = numberOrZero(statistic(raw, ee.Reducer.max(), geom, KERNEL_TRANSFORM), 'raw');
  var index = raw.divide(max.max(1e-12)).multiply(100).clamp(0, 100)
    .updateMask(raw.gt(0)).rename('HOTSPOT');
  var low = index.lte(33).rename('low');
  var mid = index.gt(33).and(index.lte(66)).rename('mid');
  var high = index.gt(66).rename('high');
  var classes = low.add(mid.multiply(2)).add(high.multiply(3)).toByte().rename('NIVEL');
  var areas = areaSums(ee.Image.cat([low, mid, high]), geom, KERNEL_TRANSFORM);
  var lowHa = numberOrZero(areas, 'low');
  var midHa = numberOrZero(areas, 'mid');
  var highHa = numberOrZero(areas, 'high');
  var sum = lowHa.add(midHa).add(highHa);
  var mean = statistic(index, ee.Reducer.mean(), geom, KERNEL_TRANSFORM);
  var support = ee.Number(change.stats.get('common_ha'));
  var stats = ee.Dictionary({
    year: year, uof: code, radius_m: code === 'ALL' ? null : RADIUS[code],
    common_ha: support, loss_ha: optionalValue(change.stats, 'loss_ha'),
    low_ha: ee.Algorithms.If(support.gt(0), lowHa, null),
    medium_ha: ee.Algorithms.If(support.gt(0), midHa, null),
    high_ha: ee.Algorithms.If(support.gt(0), highHa, null),
    hotspot_ha: ee.Algorithms.If(support.gt(0), sum, null),
    high_pct: ratio(highHa, sum, 100), mean_index: optionalValue(mean, 'HOTSPOT')
  });
  hotspotProducts[key] = {stats: stats, index: index, classes: classes, loss: change.loss};
  return hotspotProducts[key];
}

function ideamRaw(year, geom) {
  return ee.Image(ASSETS + 'IDEAM_' + year).select([0]).clip(geom).rename('IDEAM').toByte();
}

function validationProduct(year, code) {
  var key = code + '_' + year;
  if (validationProducts[key]) return validationProducts[key];
  var geom = regionFor(code);
  var raw = ideamRaw(year, geom);
  var reference = raw.eq(1).updateMask(raw.eq(1).or(raw.eq(2))).rename('reference').toByte();
  var prediction = annualProduct(year, code).cover.rename('prediction').toByte();
  var pair = reference.addBands(prediction);
  var sample = pair.stratifiedSample({
    numPoints: VALIDATION_POINTS, classBand: 'reference', region: geom,
    projection: GRID, seed: VALIDATION_SEED, dropNulls: true, tileScale: 4, geometries: true
  });
  var matrix = sample.errorMatrix('reference', 'prediction', [0, 1]);
  var cells = matrix.array();
  var tn = ee.Number(cells.get([0, 0]));
  var fp = ee.Number(cells.get([0, 1]));
  var fn = ee.Number(cells.get([1, 0]));
  var tp = ee.Number(cells.get([1, 1]));
  var n0 = tn.add(fp);
  var n1 = fn.add(tp);
  var n = n0.add(n1);
  var both = n0.gt(0).and(n1.gt(0));
  var support = reference.mask().and(prediction.mask()).selfMask();
  var areas = areaSums(support.rename('common').addBands(reference.eq(1).rename('ref_forest'))
    .addBands(reference.eq(0).rename('ref_nonforest')), geom, TRANSFORM);
  var commonHa = numberOrZero(areas, 'common');
  var refHa = numberOrZero(areas, 'ref_forest').add(numberOrZero(areas, 'ref_nonforest'));
  var metrics = ee.Dictionary({
    year: year, uof: code, n: n, n_ref_no_bosque: n0, n_ref_bosque: n1,
    tn: tn, fp: fp, fn: fn, tp: tp,
    accuracy_pct: ratio(tp.add(tn), n, 100),
    kappa: ee.Algorithms.If(both, matrix.kappa(), null),
    precision_forest_pct: ratio(tp, tp.add(fp), 100), recall_forest_pct: ratio(tp, n1, 100),
    f1_forest_pct: ratio(tp.multiply(2), tp.multiply(2).add(fp).add(fn), 100),
    iou_forest_pct: ratio(tp, tp.add(fp).add(fn), 100),
    commission_forest_pct: ratio(fp, tp.add(fp), 100), omission_forest_pct: ratio(fn, n1, 100),
    precision_nonforest_pct: ratio(tn, tn.add(fn), 100), recall_nonforest_pct: ratio(tn, n0, 100),
    f1_nonforest_pct: ratio(tn.multiply(2), tn.multiply(2).add(fn).add(fp), 100),
    common_ha: commonHa, ideam_classified_ha: refHa, evaluated_ideam_pct: ratio(commonHa, refHa, 100),
    sample_seed: VALIDATION_SEED, requested_per_class: VALIDATION_POINTS, sample_scale_m: 30
  });
  var concordance = reference.multiply(2).add(prediction).rename('CONCORDANCIA').toByte();
  validationProducts[key] = {metrics: metrics, reference: raw, prediction: prediction,
    concordance: concordance, sample: sample};
  return validationProducts[key];
}

// Exportación de resultados
var SERIES_FIELDS = {
  annual: ['year','uof','area_ha','forest_ha','nonforest_ha','nodata_ha','valid_ha',
    'forest_pct','nonforest_pct','nodata_pct','valid_pct','ndvi_median','nobs_mean',
    'threshold','sensor','scenes','candidates','sensor_candidates','scene_quality_pct','scene_ids'],
  pair: ['first','last','common_ha','a1_ha','a2_ha','net_ha','loss_ha','gain_ha','loss_pct',
    'gain_pct','signed_rate_pct','deforestation_pct'],
  change: ['common_ha','loss_ha','gain_ha','loss_pct','gain_pct']
};
function prefixProperties(dictionary, prefix, fields) {
  var out = {};
  fields.forEach(function(field) {out[prefix + field] = optionalValue(dictionary, field);});
  return ee.Dictionary(out);
}
function exportAnnualRow(year, code) {
  var data = annualStats(year, code);
  if (year > START) data = data.combine(prefixProperties(pairProduct(year-1,year,code).stats, 'pair_', SERIES_FIELDS.pair));
  if (year > START && year < END) {
    data = data.combine(prefixProperties(confirmedChange(year,code).stats, 'confirmed_', SERIES_FIELDS.change));
  }
  return ee.Feature(null,data);
}
function exportMapTask(config) {
  var year = config.hasta;
  var first = config.desde;
  config.unidades.forEach(function(code) {
    var geom = regionFor(code);
    var product, stack, transform = TRANSFORM;
    if (config.producto === 'cobertura') {
      product = annualProduct(year,code);
      stack = coverageMap(product,geom).addBands(product.ndvi).addBands(product.nobs);
    } else if (config.producto === 'cambio') {
      product = confirmedChange(year,code);
      if (!product) throw Error('Cambio confirmado disponible entre 2001 y 2024.');
      stack = product.loss.addBands(product.gain).addBands(product.common.rename('SOPORTE_TRES_FECHAS'));
    } else if (config.producto === 'comparativo') {
      if (first >= year) throw Error('El año de comparación debe ser posterior al inicial.');
      product = pairProduct(first,year,code);
      stack = product.loss.addBands(product.gain);
    } else if (config.producto === 'hotspots') {
      if (year <= START || year >= END) throw Error('Hotspots disponibles entre 2001 y 2024.');
      product = hotspotProduct(year,code);
      stack = product.index.addBands(product.classes);
      transform = KERNEL_TRANSFORM;
    } else if (config.producto === 'persistencia') {
      stack = persistenceProduct(first,year,code);
    } else if (config.producto === 'validacion') {
      if (REFERENCE_YEARS.indexOf(year) === -1) throw Error('El año carece de referencia IDEAM configurada.');
      product = validationProduct(year,code);
      stack = product.concordance.addBands(product.reference);
    } else throw Error('Producto GeoTIFF no reconocido.');
    var tag = config.producto === 'persistencia' || config.producto === 'comparativo' ? first+'_'+year : String(year);
    var name = ['Tolima',config.producto,code,tag].join('_');
    Export.image.toDrive({
      image:stack.toFloat().unmask(-9999,false).clip(geom), description:name, folder:config.carpeta,
      region:geom, crs:CRS, crsTransform:transform, maxPixels:1e9, fileFormat:'GeoTIFF',
      formatOptions:{noData:-9999}
    });
  });
}
function registerExports(config) {
  if (config.desde < START || config.hasta > END || config.desde > config.hasta ||
      config.unidades.some(function(unit) {return !ZONE_NAMES[unit];})) {
    throw Error('Verifica el intervalo 2000–2025 y los códigos de las unidades.');
  }
  if (config.tipo === 'mapa') {
    exportMapTask(config);
    print('Exportaciones GeoTIFF registradas en Tasks.');
    return;
  }
  if (config.tipo !== 'tabla') throw Error('El tipo de lote debe ser tabla o mapa.');
  var years = [];
  for (var year = config.desde; year <= config.hasta; year++) {
    if (config.producto === 'validacion' && REFERENCE_YEARS.indexOf(year) === -1) continue;
    if (config.producto === 'hotspots' && (year <= START || year >= END)) continue;
    years.push(year);
  }
  if (!years.length) throw Error('El intervalo no tiene fechas disponibles para este producto.');
  var size = config.producto === 'anual' ? 4 : 2;
  config.unidades.forEach(function(code) {
    for (var i = 0; i < years.length; i += size) {
      var block = years.slice(i,i+size);
      var rows = block.map(function(y) {
        if (config.producto === 'anual') return exportAnnualRow(y,code);
        if (config.producto === 'validacion') return ee.Feature(null,validationProduct(y,code).metrics);
        if (config.producto === 'hotspots') return ee.Feature(null,hotspotProduct(y,code).stats);
        throw Error('Producto tabular no reconocido. Usa anual, validacion o hotspots.');
      });
      var name = ['Tolima',config.producto,code,block[0],block[block.length-1]].join('_');
      var task = {collection:ee.FeatureCollection(rows), description:name,
        fileNamePrefix:name, folder:config.carpeta, fileFormat:'CSV'};
      if (config.producto === 'anual') {
        task.selectors = SERIES_FIELDS.annual.concat(SERIES_FIELDS.pair.map(function(field) {return 'pair_'+field;}),
          SERIES_FIELDS.change.map(function(field) {return 'confirmed_'+field;}));
      }
      Export.table.toDrive(task);
    }
  });
  print('Exportaciones CSV registradas en Tasks. Cada tarea identifica una UOF y un bloque de fechas.');
}

// Interfaz del panel
var P = {
  ink: '#15392D', muted: '#40594F', dark: '#073F30', accent: '#A8ED76', spring: '#53CC54',
  turquoise: '#007A71', sky: '#DCEEFF', skyLine: '#75A7CC',
  page: '#EFF6F1', paper: '#FFFFFF', edge: '#CDDCD1', mint: '#E2F6E8', rose: '#FCECEF',
  forest: '#168550', other: '#E8BD36', unknown: '#AAB9B6',
  loss: '#BF344D', gain: '#229D66', blue: '#2169A7', amber: '#90530B',
  hot: ['FFF4B5', 'FFAB38', 'ED5B24', 'BD2438'],
  validation: ['AAB9B6', 'BF344D', 'F4A343', '168550']
};
var CATEGORIES = [['Bosque', P.forest], ['No bosque', P.other], ['Sin información', P.unknown]];
var MODES = {
  anual: {title: 'Análisis anual', description: 'Cobertura y cambios de bosque por año.',
    method: 'El mapa usa la mediana de NDVI de hasta cinco escenas Landsat. Se necesitan tres observaciones válidas por píxel. La pérdida y la ganancia confirmadas se mantienen en el año siguiente.',
    variables: ['Estado de la cobertura boscosa', 'Dinámica del bosque', 'Cambio anual',
      'Vegetación', 'Evolución temporal', 'Tasa de deforestación']},
  comparativo: {title: 'Análisis comparativo', description: 'Pérdida y ganancia entre dos fechas.',
    method: 'La pérdida y la ganancia se leen en el mapa del segundo año con respecto al primero. El balance y la tasa se calculan sobre el área observada en las dos fechas.',
    variables: ['Estado de la cobertura boscosa', 'Dinámica del bosque', 'Cambio del período',
      'Vegetación', 'Indicadores del período']},
  hotspots: {title: 'Hotspots', description: 'Concentración espacial de la pérdida confirmada.',
    method: 'El punto de mayor concentración de pérdida recibe un valor de 100 para ese análisis. La severidad baja abarca valores mayores que 0 y hasta 33, la media hasta 66 y la alta por encima de 66. Se informa el área de cada nivel y la pérdida confirmada en hectáreas.',
    variables: ['Análisis espacial', 'Severidad']},
  validacion: {title: 'Validación', description: 'Concordancia con el IDEAM y errores por clase.',
    method: 'La auditoría del ensamble ponderado compara 28.111 puntos de prueba en bloques separados con el Geoportal del IDEAM. La evaluación Landsat V3 usa su propia clasificación y muestra. El mapa de bordes corresponde a la auditoría del ensamble.',
    variables: ['Matriz de confusión', 'Precisión por clase', 'Distribución de muestras', 'Interpretación']}
};
var DESCRIPTIVE = 'Análisis descriptivo';
var STATISTICS = 'Estadística';
var CONTROL_YEARS = [];
for (var y = START; y <= END; y++) CONTROL_YEARS.push(String(y));

function col(widgets, style) {
  return ui.Panel(widgets || [], ui.Panel.Layout.flow('vertical'), style || {stretch: 'horizontal'});
}
function row(widgets, style) {
  return ui.Panel(widgets || [], ui.Panel.Layout.flow('horizontal'), style || {stretch: 'horizontal'});
}
function textLabel(text, size, color, bold, centered) {
  return ui.Label(String(text), {
    fontFamily: 'Arial', fontSize: (size || 14) + 'px', color: color || P.ink,
    fontWeight: bold ? 'bold' : 'normal', whiteSpace: 'normal', backgroundColor: 'rgba(255, 255, 255, 0)',
    textAlign: centered ? 'center' : 'left', stretch: 'horizontal', margin: '3px 0'
  });
}
function title(text, size) {
  return textLabel(text, size || 18, P.dark, true);
}
function note(text) {
  return textLabel(text, 14, P.muted);
}
function action(label, callback, primary) {
  return ui.Button({label: label, onClick: callback, style: {
    stretch: 'horizontal', margin: '3px 0', padding: '2px 4px',
    color: P.dark, fontWeight: 'bold', fontSize: '13px',
    backgroundColor: primary ? P.accent : P.paper, border: '1px solid ' + (primary ? P.forest : P.edge),
    borderRadius: '5px'
  }});
}
function imageWidget(url, width, height) {
  var widget = ui.Label('', {width: width, height: height, padding: '0', backgroundColor: P.paper, margin: '0 auto'});
  if (url) widget.setImageUrl(url);
  return widget;
}
function card(heading, widgets) {
  return col((heading ? [title(heading)] : []).concat(widgets), {
    stretch: 'horizontal', padding: '12px 14px', margin: '0 0 8px 0',
    backgroundColor: P.paper, border: '1px solid ' + P.edge, borderRadius: '6px'
  });
}
function metric(label, value, caption, color) {
  return col([textLabel(label, 13, color || P.dark, true), textLabel(value, 23, color || P.dark, true),
    textLabel(caption, 12, P.muted)], {stretch: 'horizontal', margin: '3px', padding: '7px 9px',
    backgroundColor: color === P.loss ? P.rose : P.mint, border: '1px solid ' + P.edge, borderRadius: '6px'});
}
function metricGrid(items, columns) {
  var count = columns || 2;
  var rows = [];
  for (var i = 0; i < items.length; i += count) rows.push(row(items.slice(i, i + count)));
  return col(rows);
}
function formatNumber(value, digits) {
  if (value === null || value === undefined || !isFinite(Number(value))) return 'N/D';
  return Number(value).toLocaleString('es-CO', {
    minimumFractionDigits: digits, maximumFractionDigits: digits
  });
}
function units(value, label, digits) {
  var formatted = formatNumber(value, digits);
  return formatted === 'N/D' ? formatted : formatted + ' ' + label;
}
function ha(value) { return units(value, 'ha', 0); }
function pct(value) { return units(value, '%', 1); }
function rateNumber(value) {
  return (value > 0 ? '+' : '') + units(value, '%/año', 3);
}
function signedArea(value) {
  return (value > 0 ? '+' : '') + ha(value);
}
function present(value) {
  return value !== null && value !== undefined;
}
function dataTable(headers, values) {
  var width = (100 / headers.length) + '%';
  function gridRow(items, header, index) {
    return row(items.map(function(value, column) {
      var label = textLabel(value === null || value === undefined ? 'N/D' : value,
        header ? 12 : 13, header ? P.dark : P.ink, header || column === 0);
      label.style().set({width: width, stretch: 'horizontal', padding: '5px 6px', margin: '0'});
      return label;
    }), {stretch: 'horizontal', backgroundColor: header ? P.mint : (index % 2 ? P.page : P.paper)});
  }
  return col([gridRow(headers, true, 0)].concat(values.map(function(value, i) {
    return gridRow(value, false, i);
  })), {stretch: 'horizontal', margin: '7px 0'});
}
function chart(rows, labels, type, options, height) {
  var table = {
    cols: labels.map(function(name, i) {return {label: name, type: i === 0 ? 'string' : 'number'};}),
    rows: rows.map(function(record) {
      return {c: record.map(function(value, i) {
        return {v: i > 0 && (value === null || value === undefined) ? null : value};
      })};
    })
  };
  var visual = ui.Chart(table, type, options);
  visual.style().set({height: (height || 227) + 'px', stretch: 'horizontal', margin: '1px 0'});
  return visual;
}
function columnChart(rows, labels, colors, axis, stacked, height) {
  return chart(rows, labels, 'ColumnChart', {
    backgroundColor: P.paper, fontName: 'Arial', fontSize: 13,
    colors: colors, legend: {position: labels.length > 2 ? 'top' : 'none'},
    vAxis: {title: axis, minValue: 0, viewWindow: {min: 0}},
    hAxis: {slantedText: rows.length > 10, slantedTextAngle: 55, showTextEvery: rows.length > 14 ? 2 : 1},
    chartArea: {left: 75, top: 37, width: '82%', height: rows.length > 10 ? '63%' : '68%'},
    isStacked: !!stacked
  }, height);
}
var availability = {ready: false, checked: false, message: 'Comprobando las capas del proyecto…'};
var activeMode;
var auditViewActive = false;
var lastRun = null;
var generation = 0;
var requestInProgress = false;
var plotted = [];
var mapObjects = [];
var mapLinker;
var appNotice;
var zoneInput;
var annualInput;
var firstInput;
var lastInput;
var hotInput;
var referenceInput;
var resultInput;
var variableInput;
var mapLayout;
var resultLayout;
var exportLayout;
var runButton;
var exportButton;
var requestCache = {};
var seriesCache = {};
var checkedReferences = {};

function rootView(widget) {
  ui.root.widgets().reset([widget]);
  ui.root.setLayout(ui.Panel.Layout.flow('vertical'));
}
function updateAvailability(error) {
  availability.checked = true;
  availability.ready = !error;
  availability.message = error || '';
  if (auditViewActive) updateAuditAvailability();
  else if (activeMode !== 'inicio' && runButton) {
    runButton.setDisabled(!availability.ready || requestInProgress);
    appNotice.setValue(availability.message);
    if (availability.ready) showEmptyMap(currentRequest().code);
  }
}
function query(expression, callback, attempts) {
  expression.evaluate(function(value, error) {
    var limited = error && /(^|\D)429(\D|$)|Too Many Requests|Restricted Mode/i.test(String(error));
    if (limited && attempts < 2 && ui.util && typeof ui.util.setTimeout === 'function') {
      ui.util.setTimeout(function() { query(expression, callback, attempts + 1); }, 4500 * (attempts + 1));
      return;
    }
    callback(value, error);
  });
}
function verifyAssets() {
  query(ee.Dictionary({codes: STUDY.aggregate_array('cod').sort(), boundaries: TOLIMA.size()}),
    function(value, error) {
      if (error) {updateAvailability('Earth Engine no pudo consultar las capas. ' + error); return;}
      var ids = value && value.codes;
      var unique = ids && ids.length === UOF.length && UOF.every(function(code) {return ids.indexOf(code) !== -1;});
      updateAvailability(unique && value.boundaries > 0 ? null : 'Los assets deben contener el límite y los ocho códigos UOF I–VIII.');
    }, 0);
}
function select(items, initial, callback) {
  return ui.Select({items: items, value: initial, placeholder: 'Seleccionar…', onChange: callback,
    style: {stretch: 'horizontal', fontSize: '13px', margin: '3px 0 7px 0'}});
}
function inputCaption(caption) {
  return textLabel(caption, 13, P.dark, true);
}
function currentRequest() {
  var label = zoneInput.getValue();
  var code = ['ALL'].concat(UOF).filter(function(unit) {return ZONE_NAMES[unit] === label;})[0];
  var yr = activeMode === 'anual' ? annualInput.getValue() :
    activeMode === 'hotspots' ? hotInput.getValue() : referenceInput.getValue();
  return {mode: activeMode, code: code, year: Number(yr),
    first: Number(firstInput.getValue()), last: Number(lastInput.getValue())};
}
function periodName(p) {
  return p.mode === 'comparativo' ? p.first + '–' + p.last : String(p.year);
}
function inputChanged() {
  generation++;
  requestInProgress = false;
  lastRun = null;
  resultLayout.clear();
  exportLayout.clear();
  exportButton.setDisabled(true);
  runButton.setDisabled(!availability.ready);
  appNotice.setValue(availability.message);
  showEmptyMap(currentRequest().code);
}
function redrawResult() {
  variableInput.style().set('shown', resultInput.getValue() === STATISTICS);
  if (lastRun) renderResult(lastRun);
}
function showPanel(mode) {
  activeMode = mode;
  auditViewActive = false;
  lastRun = null;
  var defaultCode = mode === 'validacion' ? auditSelection.code : 'V';
  zoneInput = select(['ALL'].concat(UOF).map(function(unit) {return ZONE_NAMES[unit];}), ZONE_NAMES[defaultCode], inputChanged);
  annualInput = select(CONTROL_YEARS, '2020', inputChanged);
  lastInput = select(CONTROL_YEARS.slice(1), '2020', inputChanged);
  firstInput = select(CONTROL_YEARS.slice(0, -1), '2012', function(value) {
    var end = lastInput.getValue();
    var years = CONTROL_YEARS.filter(function(year) {return Number(year) > Number(value);});
    lastInput.items().reset(years);
    lastInput.setValue(years.indexOf(end) >= 0 ? end : years[0], false);
    inputChanged();
  });
  lastInput.items().reset(CONTROL_YEARS.filter(function(year) {return Number(year) > 2012;}));
  lastInput.setValue('2020', false);
  hotInput = select(CONTROL_YEARS.slice(1, -1), '2008', inputChanged);
  referenceInput = select(REFERENCE_YEARS.map(String), String(auditSelection.year), inputChanged);
  variableInput = select(MODES[mode].variables, MODES[mode].variables[0], redrawResult);
  resultInput = select([STATISTICS, DESCRIPTIVE], STATISTICS, redrawResult);
  var dates = mode === 'anual' ? [inputCaption('Año de análisis'), annualInput] :
    mode === 'comparativo' ? [inputCaption('Año inicial'), firstInput, inputCaption('Año de comparación'), lastInput] :
    mode === 'hotspots' ? [inputCaption('Año de pérdida confirmada'), hotInput] :
    [inputCaption('Año IDEAM'), referenceInput];
  mapLayout = col([], {stretch: 'horizontal', height: '412px', margin: '0 0 9px 0'});
  resultLayout = col();
  exportLayout = col();
  appNotice = note('');
  runButton = action('Ejecutar análisis', runAnalysis, true);
  runButton.setDisabled(requestInProgress || !availability.ready);
  exportButton = action('Exportar resultados', function() {
    if (lastRun) exportsFor(lastRun);
  }, false);
  exportButton.setDisabled(true);
  var cards = [card('Área de análisis', [zoneInput]), moduleSelector(mode)];
  if (mode === 'validacion') cards.push(validationViews('landsat'));
  cards.push(card(null, dates), card('Tipo de resultado', [resultInput, variableInput,
    runButton, exportButton, appNotice]));
  var controlView = col(cards, {width: '248px', margin: '0 10px 0 0'});
  var main = col([mapLayout, resultLayout, exportLayout],
    {stretch: 'horizontal', padding: '0 5px 10px 0'});
  rootView(col([institutionalHeader(mode),
    row([controlView, main], {stretch: 'both', padding: '10px 12px'})],
    {stretch: 'both', backgroundColor: P.page}));
  inputChanged();
}

var COVER_VIS = {min: 0, max: 2, palette: [P.other, P.forest, P.unknown]};
var NDVI_VIS = {min: -0.2, max: 1, palette: ['9D5D35', 'E7A858', 'ECE68D', '82C989', '18633B']};
var COV_LEGEND = CATEGORIES;
var NDVI_LEGEND = [['≤ −0,2', '#9D5D35'], ['≈ 0,4', '#ECE68D'], ['1,0', '#18633B']];
var LOSS_LEGEND = [['Pérdida', P.loss]];
var GAIN_LEGEND = [['Ganancia', P.gain]];
var AGREEMENT_LEGEND = [['No bosque correcto', '#' + P.validation[0]], ['Falso bosque', '#' + P.validation[1]],
  ['Bosque omitido', '#' + P.validation[2]], ['Bosque correcto', '#' + P.validation[3]]];
var SEVERITY_LEGEND = [['Baja · hasta 33', '#FCC556'], ['Media · más de 33 a 66', '#EF8B37'], ['Alta · más de 66 a 100', '#AD1D2A']];

function makeMap(mapTitle) {
  var map = ui.Map();
  map.style().set('stretch', 'both');
  map.setOptions('SATELLITE');
  map.setControlVisibility({layerList: false, drawingToolsControl: false, mapTypeControl: false, scaleControl: true});
  if (mapTitle) {
    var label = textLabel(mapTitle, 13, P.paper, true);
    label.style().set({position: 'top-right', padding: '6px 9px', margin: '8px',
      backgroundColor: P.dark, borderRadius: '4px'});
    map.add(label);
  }
  return map;
}
function showEmptyMap(code) {
  plotted = [];
  mapObjects = [];
  var geom = availability.ready ? regionFor(code) : null;
  var map = makeMap(null);
  mapLayout.widgets().reset([map]);
  if (geom) map.centerObject(geom);
  else map.setCenter(-75.22, 4.12, 8);
}
function drawLayer(name, key, img, style, legend, mapIndex, visible) {
  var layer = ui.Map.Layer(img, style, name, visible, key === 'coverage' ? 0.78 : 0.90);
  mapObjects[mapIndex].layers().add(layer);
  var entry = plotted.filter(function(item) {return item.key === key;})[0];
  if (entry) entry.layers.push(layer);
  else plotted.push({key: key, name: name, layers: [layer], legend: legend});
}
function legendRow(item) {
  return row([ui.Label('', {backgroundColor: item[1], width: '11px', height: '11px',
    borderRadius: '3px', margin: '5px 6px 0 0'}), textLabel(item[0], 12, P.ink)]);
}
function mapControlHeader(caption) {
  var header = textLabel(caption, 13, P.paper, true);
  header.style().set({padding: '5px 7px', margin: '0 0 4px', backgroundColor: P.dark, borderRadius: '4px'});
  return header;
}
var mapLegend;
function updateLegend() {
  var items = plotted.filter(function(item) {return item.check.getValue() && item.legend.length;});
  var widgets = items.length ? [mapControlHeader('Leyenda')] : [];
  items.forEach(function(item) {
    if (item.legend.length > 1) widgets.push(textLabel(item.name, 12, P.dark, true));
    item.legend.forEach(function(entry) {widgets.push(legendRow(entry));});
  });
  mapLegend.widgets().reset(widgets);
}
function applyVariableLayers(keys) {
  if (!mapLegend) return;
  plotted.forEach(function(item) {
    var shown = keys.indexOf(item.key) >= 0;
    item.layers.forEach(function(layer) {layer.setShown(shown);});
    item.check.setValue(shown, false);
  });
  updateLegend();
}
function thematicChange(name, key, image, color, legend, index) {
  drawLayer(name, key, image.selfMask(), {min: 0, max: 1, palette: [color]}, legend, index, false);
}
function renderMaps(run) {
  var p = run.p, geom = regionFor(p.code);
  plotted = [];
  var comparison = p.mode === 'comparativo';
  var left = makeMap(comparison ? 'Año inicial · ' + p.first : null);
  var right = comparison ? makeMap('Año de comparación · ' + p.last) : null;
  mapObjects = right ? [left, right] : [left];
  if (comparison) mapLinker = ui.Map.Linker(mapObjects, 'change-bounds');
  var view = comparison ? ui.SplitPanel(left, right, 'horizontal', false, {stretch: 'both'}) : left;
  if (p.mode === 'anual' || comparison) {
    var years = comparison ? [p.first, p.last] : [p.year];
    years.forEach(function(year, i) {
      var annual = annualProduct(year, p.code);
      drawLayer('Cobertura', 'coverage', coverageMap(annual, geom), COVER_VIS, COV_LEGEND, i, true);
      drawLayer('NDVI', 'ndvi', annual.ndvi, NDVI_VIS, NDVI_LEGEND, i, false);
    });
    var change = comparison ? pairProduct(p.first, p.last, p.code) : confirmedChange(p.year, p.code);
    if (change) {
      thematicChange('Pérdida',
        'loss', change.loss, P.loss, LOSS_LEGEND, comparison ? 1 : 0);
      thematicChange('Ganancia',
        'gain', change.gain, P.gain, GAIN_LEGEND, comparison ? 1 : 0);
    }
  } else if (p.mode === 'hotspots') {
    var h = hotspotProduct(p.year, p.code);
    drawLayer('Concentración relativa', 'hot', h.index, {min: 0, max: 100, palette: P.hot},
      [['0 · menor', '#' + P.hot[0]], ['50', '#' + P.hot[1]], ['100 · mayor', '#' + P.hot[3]]], 0, true);
    drawLayer('Severidad', 'severity', h.classes, {min: 1, max: 3, palette: SEVERITY_LEGEND.map(function(e) {return e[1];})},
      SEVERITY_LEGEND, 0, false);
    thematicChange('Pérdida confirmada', 'loss', h.loss, P.loss, LOSS_LEGEND, 0);
  } else {
    var v = validationProduct(p.year, p.code);
    drawLayer('Concordancia', 'agreement', v.concordance, {min: 0, max: 3, palette: P.validation}, AGREEMENT_LEGEND, 0, true);
    drawLayer('Referencia IDEAM', 'reference', v.reference.updateMask(v.reference.gte(1).and(v.reference.lte(3))),
      {min: 1, max: 3, palette: [P.forest, P.other, P.unknown]},
      [['Bosque', P.forest], ['No bosque', P.other], ['Sin información', P.unknown]], 0, false);
    drawLayer('Cobertura Landsat', 'prediction', coverageMap(annualProduct(p.year, p.code), geom),
      COVER_VIS, COV_LEGEND, 0, false);
    var sampleView = v.sample.filter(ee.Filter.eq('reference', 0)).limit(50)
      .merge(v.sample.filter(ee.Filter.eq('reference', 1)).limit(50))
      .style({color: '103D46', fillColor: 'E7F9FF', pointSize: 4, width: 1});
    drawLayer('Puntos de la muestra', 'points', sampleView, {}, [['Muestra visible', '#E7F9FF']], 0, false);
  }
  mapLegend = col();
  var checks = plotted.map(function(item) {
    item.check = ui.Checkbox(item.name, item.layers[0].getShown(), function(shown) {
      item.layers.forEach(function(layer) {layer.setShown(shown);});
      updateLegend();
    }, false, {fontSize: '12px', margin: '2px 0', stretch: 'horizontal'});
    return item.check;
  });
  var hints = comparison ? [textLabel('Pérdida y ganancia en el segundo mapa, respecto al año inicial.', 12, P.muted)] : [];
  if (p.mode === 'anual' && !change) {
    checks.push(ui.Checkbox('Pérdida', false, null, true));
    checks.push(ui.Checkbox('Ganancia', false, null, true));
    hints.push(textLabel('Cambios confirmados disponibles de 2001 a 2024.', 12, P.muted));
  }
  var controls = col([mapControlHeader('Capas')].concat(checks, hints, [mapLegend]), {
    width: '186px', padding: '8px', margin: '0 0 0 7px', backgroundColor: P.paper,
    border: '1px solid ' + P.edge, borderRadius: '6px'
  });
  mapLayout.widgets().reset([row([view, controls], {stretch: 'both'})]);
  left.centerObject(geom);
  updateLegend();
}

function modelRequest(p) {
  if (p.mode === 'anual') return annualRecord(p.year, p.code);
  if (p.mode === 'hotspots') return hotspotProduct(p.year, p.code).stats;
  if (p.mode === 'validacion') return validationProduct(p.year, p.code).metrics;
  return ee.Dictionary({
    first: annualStats(p.first, p.code), last: annualStats(p.last, p.code),
    pair: pairProduct(p.first, p.last, p.code).stats
  });
}
function runAnalysis() {
  if (requestInProgress || !availability.ready) return;
  var p = currentRequest();
  var key = [p.mode, p.code, periodName(p)].join('_');
  var token = ++generation;
  requestInProgress = true;
  runButton.setDisabled(true);
  exportButton.setDisabled(true);
  appNotice.setValue('Calculando ' + MODES[p.mode].title.toLowerCase() + '…');
  exportLayout.clear();
  function finish(value, error) {
    if (token !== generation) return;
    requestInProgress = false;
    if (runButton) runButton.setDisabled(!availability.ready);
    if (error || !value) {
      appNotice.setValue('El cálculo no terminó. ' + String(error || 'Earth Engine no devolvió datos.'));
      return;
    }
    requestCache[key] = value;
    lastRun = {p: p, result: value, token: token, seriesByPeriod: {}};
    appNotice.setValue('');
    exportButton.setDisabled(false);
    renderMaps(lastRun);
    renderResult(lastRun);
  }
  if (requestCache[key]) {
    finish(requestCache[key], null);
    return;
  }
  function calculate() {
    if (token !== generation) {finish(null, null); return;}
    try {query(modelRequest(p), finish, 0);} catch (err) {finish(null, err);}
  }
  if (p.mode === 'validacion' && !checkedReferences[p.year]) {
    query(ee.Image(ASSETS + 'IDEAM_' + p.year).bandNames(), function(bands,error) {
      if (error || !bands || bands.length !== 1) {
        finish(null,error || 'Se requiere una referencia IDEAM de una banda categórica.');
        return;
      }
      checkedReferences[p.year] = true;
      calculate();
    }, 0);
  } else calculate();
}

function compositionRows(core) {
  return [['Bosque', core.forest_ha, core.forest_pct],
    ['No bosque', core.nonforest_ha, core.nonforest_pct],
    ['Sin información', core.nodata_ha, core.nodata_pct]];
}
function annualComposition(core) {
  var values = compositionRows(core);
  var donut = chart(values.map(function(v) {return v.slice(0, 2);}), ['Clase', 'Hectáreas'], 'PieChart', {
      backgroundColor: P.paper, fontName: 'Arial', fontSize: 13, colors: [P.forest, P.other, P.unknown],
      pieHole: 0.54, pieSliceText: 'percentage', legend: {position: 'right'},
      chartArea: {left: 12, top: 10, width: '91%', height: '87%'}
    }, 183);
  var table = dataTable(['Cobertura', 'Superficie', 'Proporción'],
    values.map(function(v) {return [v[0], ha(v[1]), pct(v[2])];}));
  return row([
    card('Composición territorial · ' + core.year, [donut]),
    card('Superficie por clase', [table, note(ha(core.valid_ha) + ' con información suficiente.')])
  ], {stretch: 'horizontal'});
}
function transitionChart(change, caption) {
  if (!change || change.loss_ha === null || change.loss_ha === undefined) {
    return card('Pérdida y ganancia', [note(caption)]);
  }
  return card('Pérdida y ganancia', [
    metricGrid([metric('Pérdida', ha(change.loss_ha), pct(change.loss_pct) + ' del bosque inicial comparable', P.loss),
      metric('Ganancia', ha(change.gain_ha), pct(change.gain_pct) + ' del no bosque inicial comparable', P.forest)]),
    columnChart([['Transiciones', change.loss_ha, change.gain_ha]], ['Cambio','Pérdida','Ganancia'],
      [P.loss, P.gain], 'Superficie (ha)', false, 182),
    note(caption + ' Se evaluaron ' + ha(change.common_ha) + '.')
  ]);
}
function endpointsCard(pair) {
  if (!pair) return card('Cambio del bosque', [note('La serie comienza en 2000.')]);
  if (!pair.common_ha) return card('Cambio del bosque', [note('Las dos fechas carecen de superficie observada en común.')]);
  return card('Cambio del bosque ' + pair.first + '–' + pair.last, [
    metricGrid([metric('Bosque ' + pair.first, ha(pair.a1_ha), 'Área común'),
      metric('Bosque ' + pair.last, ha(pair.a2_ha), 'Área común'),
      metric('Balance del bosque', signedArea(pair.net_ha), 'Superficie final menos inicial', pair.net_ha < 0 ? P.loss : P.forest)], 3),
    note('Área observada en ambos años · ' + ha(pair.common_ha) + '.'),
    columnChart([[String(pair.first), pair.a1_ha], [String(pair.last), pair.a2_ha]],
      ['Año','Bosque comparable'], [P.forest], 'Superficie (ha)', false, 182)
  ]);
}
function explainRate(pair) {
  if (!pair || pair.signed_rate_pct === null || pair.signed_rate_pct === undefined) {
    return 'La tasa requiere bosque inicial y final mayor que cero dentro del área común.';
  }
  if (pair.signed_rate_pct < 0) return 'La superficie de bosque observada en ambas fechas se redujo.';
  if (pair.signed_rate_pct > 0) return 'La superficie de bosque observada en ambas fechas aumentó.';
  return 'La superficie de bosque comparable tuvo el mismo valor en las dos fechas.';
}
function rateCard(pair) {
  if (!pair || !pair.common_ha || !present(pair.signed_rate_pct)) {
    return card('Tasa de deforestación', [note(explainRate(pair))]);
  }
  var decline = pair.signed_rate_pct < 0;
  var color = decline ? P.loss : P.forest;
  return card('Tasa anual de cambio forestal', [
    metricGrid([metric('Tasa anual con signo', rateNumber(pair.signed_rate_pct),
        pair.first + '–' + pair.last + ' · área comparable', color),
      metric('Balance de bosque', signedArea(pair.net_ha), 'Superficie final menos inicial', color)]),
    note(explainRate(pair) + (decline ? ' La magnitud de la disminución anual fue ' +
      units(pair.deforestation_pct, '%/año', 3) + '.' : ''))
  ]);
}
function vegetationCard(core) {
  var interpretation = present(core.ndvi_median) ?
    'El NDVI mediano fue ' + formatNumber(core.ndvi_median, 3) + ' en el área con datos. El índice expresa el vigor de la vegetación y puede incluir cultivos y otras coberturas vegetadas. Para interpretarlo, consulta junto al mapa la proporción de superficie observada (' + pct(core.valid_pct) + ').' :
    'El año carece de observaciones suficientes para estimar el NDVI mediano.';
  return card('Vegetación ' + core.year, [
    metricGrid([metric('NDVI mediano', formatNumber(core.ndvi_median, 3), 'Píxeles con al menos tres observaciones', P.forest),
      metric('Umbral de bosque', core.threshold === null ? 'Por UOF' : formatNumber(core.threshold, 2),
        'Criterio fijo para la serie de cada unidad', P.turquoise),
      metric('Área observada', pct(core.valid_pct), 'Píxeles con datos suficientes', P.turquoise)],
      3),
    note(interpretation)
  ]);
}
function periodComparison(run) {
  var a = run.result.first, b = run.result.last;
  var left = compositionRows(a), right = compositionRows(b);
  return card('Cobertura observada en cada fecha', [
    columnChart(left.map(function(v, i) {return [v[0], v[1], right[i][1]];}),
      ['Clase', String(a.year), String(b.year)], [P.forest, P.blue], 'Superficie (ha)', false),
    dataTable(['Cobertura', String(a.year), String(b.year)], left.map(function(v, i) {
      return [v[0], ha(v[1]) + ' · ' + pct(v[2]), ha(right[i][1]) + ' · ' + pct(right[i][2])];
    })),
    note('Cada fecha incluye sus propias zonas sin información. El cambio territorial del período se calcula en el soporte común.')
  ]);
}
function comparativeVegetation(run) {
  var a = run.result.first, b = run.result.last;
  return card('Vegetación en las dos fechas', [
    metricGrid([metric('NDVI mediano ' + a.year, formatNumber(a.ndvi_median, 3), pct(a.valid_pct) + ' del área con NDVI válido'),
      metric('NDVI mediano ' + b.year, formatNumber(b.ndvi_median, 3), pct(b.valid_pct) + ' del área con NDVI válido', P.blue)]),
    note('Cada mediana resume la distribución espacial dentro del área observada ese año. Una diferencia de cobertura válida cambia el conjunto de píxeles representados.')
  ]);
}

function meanClient(list) {
  return list.length ? list.reduce(function(sum, value) {return sum + value;}, 0) / list.length : null;
}
function storedSeries(code, first, last) {
  if (!STORED_SERIES[code]) return null;
  return STORED_SERIES[code].slice(first - START, last - START + 1).map(function(item, i) {
    return {
      core: {uof: code, year: first + i, forest_ha: item[0], nonforest_ha: item[1],
        nodata_ha: item[2], valid_ha: item[0] + item[1]},
      change: present(item[3]) ? {common_ha: item[3], loss_ha: item[4], gain_ha: item[5]} : null
    };
  });
}
function seriesPanel(run, comparative) {
  var p = run.p;
  var first = comparative ? p.first : START, last = comparative ? p.last : END;
  var key = [p.code, first, last, comparative ? 'periodo' : 'cobertura'].join('_');
  var host = col();
  var status = note('');
  var load = action('Calcular serie ' + first + '–' + last, start, true);
  var graph = col();
  host.widgets().reset([load, status, graph]);

  function show(entries, failed, complete, precalculated) {
    var rows = entries.filter(function(entry) {return !!entry;});
    var widgets;
    if (comparative) {
      var observed = rows.filter(function(entry) {return entry.core.valid_ha > 0;});
      var values = observed.map(function(entry) {return entry.core.forest_ha;}).sort(function(a,b) {return a-b;});
      var middle = Math.floor(values.length / 2);
      var median = values.length ? (values[middle] + values[Math.floor((values.length - 1)/2)]) / 2 : null;
      var average = meanClient(values);
      var sd = values.length > 1 ? Math.sqrt(meanClient(values.map(function(value) {return Math.pow(value-average,2);}))) : null;
      var changes = rows.filter(function(entry) {
        return entry.core.year > first && entry.change && entry.change.common_ha > 0;
      });
      var meanLoss = meanClient(changes.map(function(entry) {return entry.change.loss_ha;}));
      var meanGain = meanClient(changes.map(function(entry) {return entry.change.gain_ha;}));
      widgets = [
        metricGrid([metric('Media', ha(average), 'Bosque observado por año'),
          metric('Mediana', ha(median), 'Bosque observado por año'),
          metric('Mínimo', ha(values.length ? values[0] : null), 'Bosque observado por año', P.amber),
          metric('Máximo', ha(values.length ? values[values.length - 1] : null), 'Bosque observado por año', P.blue)], 4),
        dataTable(['Indicador', 'Valor'], [
          ['Desviación estándar poblacional', ha(sd)],
          ['Pérdida confirmada media', ha(meanLoss)], ['Ganancia confirmada media', ha(meanGain)]
        ]),
        note(values.length + ' de ' + (last - first + 1) + ' años con superficie observada. ' +
          changes.length + ' años con pérdida y ganancia confirmadas evaluables.')
      ];
      if (values.length) widgets.splice(1, 0, columnChart([
        ['Bosque observado', average, median, values[0], values[values.length - 1]]
      ], ['Indicador','Media','Mediana','Mínimo','Máximo'], [P.forest, P.gain, P.amber, P.blue], 'Superficie (ha)', false, 182));
    } else {
      widgets = [columnChart(entries.map(function(entry,i) {
        var c = entry && entry.core;
        return [String(first + i), c ? c.forest_ha : null, c ? c.nonforest_ha : null, c ? c.nodata_ha : null];
      }), ['Año','Bosque','No bosque','Sin información'], [P.forest, P.other, P.unknown], 'Superficie (ha)', false, 266),
      note('Las barras grises indican cuánta superficie quedó sin observar en cada año.')];
    }
    graph.widgets().reset(widgets);
    if (complete) {
      status.setValue(failed.length ? 'Años pendientes por error de cálculo: ' + failed.join(', ') + '.' :
        (precalculated ? 'Serie precalculada incluida en el código. Puedes volver a calcularla con Earth Engine.' : ''));
      load.setDisabled(!failed.length && !precalculated);
      load.style().set('shown', failed.length > 0 || !!precalculated);
      if (rows.length) graph.add(csvButton(rows.map(function(entry) {
        return flattenResult(entry, {uof:p.code, modo:'serie', fuente:precalculated ? 'precalculada' : 'Earth Engine'});
      }), 'Tolima_serie_' + key, run));
    }
  }
  function start() {
    var token = run.token;
    if (seriesCache[key]) {show(seriesCache[key], [], true); return;}
    if (run.seriesByPeriod[key]) {
      status.setValue('Esta serie se está calculando. Al terminar puedes volver a seleccionarla.');
      return;
    }
    run.seriesByPeriod[key] = true;
    load.setDisabled(true);
    var entries = [], failed = [];
    function next(year) {
      if (token !== generation) {delete run.seriesByPeriod[key]; return;}
      if (year > last) {
        delete run.seriesByPeriod[key];
        if (!failed.length) seriesCache[key] = entries;
        show(entries, failed, true);
        return;
      }
      status.setValue('Procesando ' + year + ' de ' + last + '…');
      var expression = comparative ? annualRecord(year, p.code) : annualStats(year,p.code);
      query(expression, function(value, error) {
        if (error || !value) {failed.push(year); entries.push(null);}
        else entries.push(comparative ? value : {core:value});
        next(year+1);
      }, 0);
    }
    next(first);
  }
  var ready = seriesCache[key] || storedSeries(p.code, first, last);
  if (ready) show(ready, [], true, !seriesCache[key]);
  return card(comparative ? 'Indicadores del período' : 'Evolución temporal ' + first + '–' + last, [host]);
}

function annualSummary(run) {
  var r = run.result, p = run.p, c = r.core;
  var comparison = r.pair && r.pair.common_ha > 0 ? ' El balance sobre el área comparable con ' +
    r.pair.first + ' fue de ' + signedArea(r.pair.net_ha) + '.' : '';
  var interpretation = c.valid_ha > 0 ? 'En ' + p.year + ' se clasificaron ' + ha(c.forest_ha) +
    ' de bosque y ' + ha(c.nonforest_ha) + ' de no bosque. El ' + pct(c.nodata_pct) +
    ' del territorio quedó sin información suficiente.' + comparison :
    'Las imágenes de ' + p.year + ' no aportaron suficientes observaciones para clasificar el área.';
  return card('Estado de la cobertura boscosa · ' + p.year, [
    metricGrid([metric('Bosque', pct(c.forest_pct), ha(c.forest_ha), P.forest),
      metric('No bosque', pct(c.nonforest_pct), ha(c.nonforest_ha), P.amber),
      metric('Sin información', pct(c.nodata_pct), ha(c.nodata_ha), P.muted),
      metric('Cambio anual del bosque', r.pair ? rateNumber(r.pair.signed_rate_pct) : 'N/D',
        'Área comparable con el año anterior', r.pair && r.pair.signed_rate_pct < 0 ? P.loss : P.turquoise)], 4),
    note(interpretation)
  ]);
}
function comparativeSummary(run) {
  var a = run.result.first, b = run.result.last, d = run.result.pair;
  return card('Comparación ' + a.year + '–' + b.year, [
    metricGrid([metric('Bosque ' + a.year, ha(d.a1_ha), 'Área con datos en ambas fechas'),
      metric('Bosque ' + b.year, ha(d.a2_ha), 'Área con datos en ambas fechas', P.blue),
      metric('Cambio neto', signedArea(d.net_ha), 'Superficie final menos inicial', d.net_ha < 0 ? P.loss : P.forest),
      metric('Variación anual', rateNumber(d.signed_rate_pct), 'Tasa en el área comparable', P.turquoise)], 4),
    note(d.common_ha > 0 ? 'En ' + ha(d.common_ha) + ' con datos de ambas fechas se observaron ' + ha(d.loss_ha) +
      ' de pérdida y ' + ha(d.gain_ha) + ' de ganancia respecto a ' + a.year + '. ' + explainRate(d) :
      'El intervalo seleccionado carece de superficie con datos en común.')
  ]);
}
function hotspotSummary(run) {
  var m = run.result;
  var radius = m.radius_m === null ? '2 a 3 km según la UOF' : units(m.radius_m / 1000, 'km', 1);
  return card('Análisis espacial · ' + run.p.year, [
    metricGrid([metric('Pérdida confirmada', ha(m.loss_ha), 'Observada con persistencia', P.loss),
      metric('Superficie de hotspots', ha(m.hotspot_ha), 'Área de concentración relativa positiva', P.amber),
      metric('Área evaluable', ha(m.common_ha), 'Datos en las tres fechas', P.turquoise),
      metric('Radio de análisis', radius, 'Vecindad para estimar concentración')], 4)
  ]);
}
function hotspotSeverity(m) {
  if (!present(m.hotspot_ha)) return card('Distribución por severidad', [note('La clasificación requiere observaciones en las tres fechas.')]);
  if (m.hotspot_ha === 0) return card('Distribución por severidad', [note('No se detectaron hotspots en el área observada.')]);
  var rows = [['Baja', m.low_ha], ['Media', m.medium_ha], ['Alta', m.high_ha]];
  return row([
    card('Superficie por severidad', [
      columnChart([['Severidad',m.low_ha,m.medium_ha,m.high_ha]], ['Nivel','Baja','Media','Alta'],
        SEVERITY_LEGEND.map(function(level) {return level[1];}), 'Superficie (ha)', false, 183)
    ]),
    card('Distribución por nivel', [
      dataTable(['Nivel','Superficie','% de hotspots'], rows.map(function(level) {
        return [level[0], ha(level[1]), pct(100 * level[1] / m.hotspot_ha)];
      }).concat([['Total', ha(m.hotspot_ha), pct(100)]]))
    ])
  ]);
}
function validationText(m) {
  if (m.n === 0) return 'La referencia y el mapa Landsat carecen de puntos válidos en común.';
  if (m.kappa === null || m.kappa === undefined) return 'La muestra solo contiene una clase de referencia. Kappa queda como N/D.';
  var statement = 'La muestra incluyó ' + formatNumber(m.n_ref_no_bosque,0) + ' puntos IDEAM de no bosque y ' +
    formatNumber(m.n_ref_bosque,0) + ' de bosque. ';
  if (m.fp > m.fn) return statement + 'El error más frecuente fue clasificar no bosque como bosque (' + formatNumber(m.fp,0) + ' puntos).';
  if (m.fn > m.fp) return statement + 'El error más frecuente fue omitir el bosque (' + formatNumber(m.fn,0) + ' puntos).';
  return statement + 'La omisión de bosque y los falsos bosques tuvieron el mismo número de puntos.';
}
function validationOverview(run) {
  var m = run.result;
  return card('Validación Landsat V3 · ' + run.p.year, [
    metricGrid([metric('Exactitud muestral', pct(m.accuracy_pct), 'Aciertos sobre el total de la muestra', P.forest),
      metric('Kappa', formatNumber(m.kappa,3), 'Concordancia más allá del acuerdo esperado', P.amber),
      metric('Puntos evaluados', formatNumber(m.n,0), 'Hasta 500 por clase IDEAM', P.turquoise),
      metric('Área común válida', ha(m.common_ha), pct(m.evaluated_ideam_pct) + ' del área clasificada por IDEAM', P.blue)], 4),
    note(validationText(m))
  ]);
}
function matrixCard(m, model) {
  var label = model || 'Landsat';
  return card('Matriz de confusión', [
    dataTable(['Referencia IDEAM ↓', label + ' no bosque', label + ' bosque', 'Total'],
      [['No bosque',m.tn,m.fp,m.n_ref_no_bosque], ['Bosque',m.fn,m.tp,m.n_ref_bosque],
        ['Total',m.tn+m.fn,m.fp+m.tp,m.n]]),
    note('Las filas corresponden al IDEAM y las columnas a la predicción.')
  ]);
}
function classAccuracy(m) {
  return card('Precisión por clase', [
    dataTable(['Clase','Precisión','Sensibilidad','F1'],
      [['Bosque',pct(m.precision_forest_pct),pct(m.recall_forest_pct),pct(m.f1_forest_pct)],
        ['No bosque',pct(m.precision_nonforest_pct),pct(m.recall_nonforest_pct),pct(m.f1_nonforest_pct)]]),
    note('De los puntos marcados como bosque, el ' + pct(m.commission_forest_pct) +
      ' fue falso bosque. Se omitió el ' + pct(m.omission_forest_pct) + ' del bosque de referencia.')
  ]);
}
function sampleDistribution(m) {
  return card('Distribución muestral', [
    columnChart([['No bosque',m.n_ref_no_bosque,m.tn+m.fn],['Bosque',m.n_ref_bosque,m.fp+m.tp]],
      ['Clase','Referencia IDEAM','Predicción Landsat'], [P.blue,P.forest], 'Puntos', false, 212),
    note('Diseño estratificado por la clase del IDEAM. La exactitud de esta muestra balanceada corresponde al soporte común evaluado.')
  ]);
}

function renderResult(run) {
  var p = run.p, r = run.result;
  var v = variableInput.getValue();
  var descriptive = resultInput.getValue() === DESCRIPTIVE;
  var cards = [];
  var layers = [];
  if (p.mode === 'anual') {
    var unavailable = p.year === START ? '2000 es el primer año de la serie.' :
      p.year === END ? '2025 carece del año siguiente necesario para confirmar pérdida y ganancia.' :
      'Las tres fechas carecen de superficie observada en común.';
    var change = function() {
      return transitionChart(r.change, r.change && r.change.common_ha > 0 ?
        'Cambio confirmado entre ' + (p.year-1) + ' y ' + p.year + ' con persistencia en ' + (p.year+1) + '.' : unavailable);
    };
    var annualOptions = {
      'Estado de la cobertura boscosa': [function() {return annualComposition(r.core);}, ['coverage']],
      'Dinámica del bosque': [change, ['coverage','loss','gain']],
      'Cambio anual': [function() {return endpointsCard(r.pair);}, ['coverage']],
      'Vegetación': [function() {return vegetationCard(r.core);}, ['ndvi']],
      'Evolución temporal': [function() {return seriesPanel(run,false);}, ['coverage']],
      'Tasa de deforestación': [function() {return rateCard(r.pair);}, ['coverage']]
    };
    if (descriptive || v === 'Estado de la cobertura boscosa') cards.push(annualSummary(run));
    if (descriptive) cards = cards.concat(Object.keys(annualOptions).map(function(key) {return annualOptions[key][0]();}));
    else cards.push(annualOptions[v][0]());
    layers = descriptive ? ['coverage'] : annualOptions[v][1];
  } else if (p.mode === 'comparativo') {
    var comparativeOptions = {
      'Estado de la cobertura boscosa': [function() {return periodComparison(run);}, ['coverage']],
      'Dinámica del bosque': [function() {return transitionChart(r.pair, r.pair.common_ha ?
        'Transiciones entre las dos fechas respecto al año inicial.' : 'No hay área común válida.');}, ['coverage','loss','gain']],
      'Cambio del período': [function() {return col([endpointsCard(r.pair), rateCard(r.pair)]);}, ['coverage','loss','gain']],
      'Vegetación': [function() {return comparativeVegetation(run);}, ['ndvi']],
      'Indicadores del período': [function() {return seriesPanel(run,true);}, ['coverage']]
    };
    if (descriptive || v === 'Estado de la cobertura boscosa') cards.push(comparativeSummary(run));
    if (descriptive) cards = cards.concat(Object.keys(comparativeOptions).map(function(key) {return comparativeOptions[key][0]();}));
    else cards.push(comparativeOptions[v][0]());
    layers = descriptive ? ['coverage','loss','gain'] : comparativeOptions[v][1];
  } else if (p.mode === 'hotspots') {
    if (descriptive || v === 'Análisis espacial') cards.push(hotspotSummary(run));
    if (descriptive || v === 'Severidad') cards.push(hotspotSeverity(r));
    layers = v === 'Severidad' && !descriptive ? ['severity'] : ['hot','loss'];
  } else {
    cards = [validationOverview(run)];
    if (descriptive || v === 'Matriz de confusión') cards.push(matrixCard(r));
    if (descriptive || v === 'Precisión por clase') cards.push(classAccuracy(r));
    if (v === 'Distribución de muestras' && !descriptive) cards.push(sampleDistribution(r));
    if (v === 'Interpretación' && !descriptive) cards.push(card('Alcance de la validación', [
      note('Los resultados describen la concordancia de la clasificación final con IDEAM en el soporte común y en los puntos seleccionados. La proporción de aciertos por clase se interpreta junto con el soporte evaluado.')]));
    layers = v === 'Distribución de muestras' && !descriptive ? ['agreement','points'] : ['agreement'];
  }
  resultLayout.widgets().reset(cards);
  applyVariableLayers(layers);
}

function flattenResult(value, initial) {
  var result = initial || {};
  function visit(obj, prefix) {
    Object.keys(obj).forEach(function(field) {
      var key = prefix + field, val = obj[field];
      if (val !== null && typeof val === 'object' && !Array.isArray(val)) visit(val, key + '_');
      else result[key] = val === null || val === undefined ? '' : val;
    });
  }
  visit(value, '');
  return result;
}
function downloadLabel(label, url) {
  var target = textLabel(label, 13, P.turquoise, true);
  target.setUrl(url);
  return target;
}
function csvButton(rows, name, run) {
  var button;
  var host = col();
  button = action('Preparar CSV', function() {
    button.setDisabled(true);
    host.widgets().reset([note('Preparando el enlace…')]);
    var fields = {};
    rows.forEach(function(record) {Object.keys(record).forEach(function(key) {fields[key] = true;});});
    var data = ee.FeatureCollection(rows.map(function(record) {return ee.Feature(null,record);}));
    data.getDownloadURL('CSV', Object.keys(fields), name, function(url, error) {
      button.setDisabled(false);
      if (run.token !== generation) return;
      host.widgets().reset([error || !url ? note('Error de descarga. ' + String(error || 'Enlace vacío.')) :
        downloadLabel('Descargar ' + name + '.csv', url)]);
    });
  }, false);
  return col([button, host]);
}
function downloadableLayers(run) {
  var p = run.p, geom = regionFor(p.code), options = [];
  function add(name, img, scale, vector) {
    options.push({name:name, image:img, scale:scale, vector:vector});
  }
  function cover(year) {
    var prod = annualProduct(year, p.code);
    var cov = coverageMap(prod, geom);
    add('COBERTURA_' + year, cov, 30, cov);
    add('NDVI_' + year, prod.ndvi, 30, null);
    add('NOBS_' + year, prod.nobs, 30, null);
    add('MAPA_COBERTURA_RGB_' + year, cov.visualize(COVER_VIS), 30, null);
  }
  function changes(product, suffix) {
    if (!product) return;
    add('PERDIDA_' + suffix, product.loss, 30, product.loss.selfMask());
    add('GANANCIA_' + suffix, product.gain, 30, product.gain.selfMask());
  }
  if (p.mode === 'anual') {
    cover(p.year);
    changes(confirmedChange(p.year,p.code), 'CONFIRMADA_' + p.year);
  } else if (p.mode === 'comparativo') {
    cover(p.first);
    cover(p.last);
    changes(pairProduct(p.first,p.last,p.code), p.first + '_' + p.last);
    var persistence = persistenceProduct(p.first,p.last,p.code);
    add('PERSISTENCIA_' + p.first + '_' + p.last,persistence,30,null);
  } else if (p.mode === 'hotspots') {
    var h = hotspotProduct(p.year,p.code);
    add('HOTSPOT_' + p.year, h.index, 120, null);
    add('SEVERIDAD_' + p.year, h.classes, 120, h.classes);
    add('PERDIDA_CONFIRMADA_' + p.year, h.loss, 30, h.loss.selfMask());
    add('MAPA_HOTSPOT_RGB_' + p.year, h.index.visualize({min:0,max:100,palette:P.hot}),120,null);
  } else {
    var validation = validationProduct(p.year, p.code);
    add('CONCORDANCIA_' + p.year,validation.concordance,30,validation.concordance);
    add('IDEAM_' + p.year,validation.reference,30,validation.reference);
    cover(p.year);
  }
  return options;
}
function exportsFor(run) {
  var p = run.p, geom = regionFor(p.code);
  var stem = ['Tolima',p.mode,p.code,periodName(p).replace('–','_')].join('_');
  var panel = card('Exportar resultados', [
    csvButton([flattenResult(run.result,{uof:p.code,modo:p.mode})],stem,run),
    note('Selecciona un sector para descargar capas individuales en GeoTIFF o GeoJSON. Los sectores limitan el tamaño de cada descarga.')
  ]);
  var options = downloadableLayers(run);
  var sector = select(['Cargando…'], 'Cargando…');
  var thematic = select(options.map(function(option) {return option.name;}), options[0].name);
  var links = col();
  var features = [];
  var tifButton = action('Preparar GeoTIFF', function() {prepare(false);}, false);
  var vectorButton = action('Preparar GeoJSON', function() {prepare(true);}, false);
  var inProgress = false;

  function option() {
    return options.filter(function(layer) {return layer.name === thematic.getValue();})[0];
  }
  function toggle() {
    tifButton.setDisabled(inProgress || !features.length);
    vectorButton.setDisabled(inProgress || !features.length || !option().vector);
  }
  thematic.onChange(toggle);
  function prepare(vector) {
    if (inProgress || !features.length) return;
    var index = Number(sector.getValue().split(' ')[1]) - 1;
    var id = stem + '_' + option().name + '_sector_' + (index+1);
    var region = ee.Geometry(features[index].geometry).intersection(geom, 1);
    var image = option();
    inProgress = true;
    toggle();
    links.widgets().reset([note('Preparando la descarga del sector…')]);
    function done(url, error) {
      if (run.token !== generation) return;
      inProgress = false;
      toggle();
      links.widgets().reset([error || !url ? note('No se generó la descarga. ' + String(error || 'Enlace vacío.')) :
        downloadLabel('Descargar ' + id + (vector ? '.geojson' : '.tif'), url)]);
    }
    try {
      if (vector) {
        var fc = image.vector.toInt().rename('clase').reduceToVectors({
          geometry:region, crs:CRS, crsTransform:image.scale === 120 ? KERNEL_TRANSFORM : TRANSFORM,
          geometryType:'polygon', eightConnected:true, labelProperty:'clase', maxPixels:1e7, tileScale:4
        });
        fc.getDownloadURL('GeoJSON',null,id,done);
      } else {
        image.image.clip(region).getDownloadURL({name:id,region:region,crs:CRS,
          scale:image.scale,format:'GEO_TIFF'}, done);
      }
    } catch (error) {done(null,error);}
  }
  toggle();
  panel.add(inputCaption('Sector'));
  panel.add(sector);
  panel.add(inputCaption('Capa'));
  panel.add(thematic);
  panel.add(row([tifButton,vectorButton]));
  panel.add(links);
  exportLayout.widgets().reset([panel]);
  var cells = geom.coveringGrid(ee.Projection(CRS), 15000).map(function(feature) {
    var center = feature.geometry().centroid(1).coordinates();
    return feature.set('orden', ee.Number(center.get(1)).multiply(-1000).add(center.get(0)));
  }).sort('orden');
  query(cells, function(value,error) {
    if (run.token !== generation) return;
    if (error || !value || !value.features.length) {
      links.add(note('No se pudieron calcular los sectores. ' + String(error || 'Sin sectores.')));
      return;
    }
    features = value.features;
    var names = features.map(function(feature,i) {return 'Sector ' + (i+1);});
    sector.items().reset(names);
    sector.setValue(names[0],false);
    toggle();
  }, 0);
}

// Inicio y navegación
var APP_TITLE = 'Panel de monitoreo de bosques en el Tolima';

function systemInformation(mode) {
  var paragraphs = mode ? [
    note(MODES[mode].method)
  ] : [
    note('Consulta la cobertura de bosque en las ocho Unidades de Ordenación Forestal (UOF) del Tolima entre 2000 y 2025. Los mapas de la serie se basan en imágenes Landsat y distinguen bosque, no bosque y sin información suficiente.'),
    note('El análisis anual resume la cobertura y su evolución. El comparativo mide la pérdida, la ganancia y el balance entre dos fechas dentro del área observada en ambas. Hotspots muestra dónde se concentró la pérdida confirmada.'),
    note('Validación reúne las matrices de confusión de cinco años frente al IDEAM. Dentro de ese módulo puedes explorar los errores cercanos a los bordes de bosque por UOF y año.')
  ];
  var body = card(null, paragraphs);
  body.style().set({shown: false, maxWidth: '820px', margin: '6px auto 0'});
  return body;
}

function institutionalHeader(mode) {
  var home = !mode;
  var logos = row([
    imageWidget(ART.ut, '76px', '76px'),
    col([
      textLabel('Universidad del Tolima', home ? 19 : 16, P.dark, true, true),
      textLabel('Facultad de Ingeniería Forestal', 14, P.muted, false, true)
    ], {width: '229px', padding: '12px 0 0'}),
    imageWidget(ART.fif, '76px', '76px')
  ], {width: '381px', margin: '0 auto'});
  var heading = textLabel(APP_TITLE, home ? 32 : 25, P.dark, true, true);
  var details = systemInformation(mode);
  var info = action('Información del sistema', function() {
    var open = details.style().get('shown');
    details.style().set('shown', !open);
    info.setLabel(open ? 'Información del sistema' : 'Cerrar información del sistema');
  }, false);
  var show = [info];
  if (!home) show.push(action('Inicio', showWelcome, false));
  var widgets = [logos, heading];
  if (home) widgets.push(textLabel('Cobertura y cambios del bosque · Landsat 2000–2025', 15, P.muted, false, true));
  widgets.push(row(show, {width: home ? '220px' : '300px', margin: '5px auto 0'}), details);
  return col(widgets, {stretch: 'horizontal', backgroundColor: P.paper,
    padding: home ? '12px 14px 10px' : '4px 12px 7px',
    borderColor: P.spring, borderStyle: 'solid', borderWidth: '5px 0 0 0'});
}

function navigate(mode) {
  if (mode === activeMode) return;
  if (mode === 'validacion') showAuditPanel(false);
  else showPanel(mode);
}

function moduleSelector(mode) {
  var buttons = Object.keys(MODES).map(function(key) {
    var selected = key === mode;
    var button = action(MODES[key].title, function() {navigate(key);}, false);
    button.style().set({backgroundColor: selected ? P.sky : P.paper,
      border: '1px solid ' + (selected ? P.skyLine : P.edge)});
    return col([button], {stretch: 'horizontal', margin: '2px 0',
      backgroundColor: selected ? P.sky : P.paper, padding: selected ? '0 3px 0 7px' : '0 3px',
      borderColor: selected ? P.blue : P.paper, borderStyle: 'solid', borderWidth: '0 0 0 3px'});
  });
  return card('Módulo', buttons);
}

function showWelcome() {
  generation++;
  lastRun = null;
  activeMode = 'inicio';
  auditViewActive = false;
  var tiles = Object.keys(MODES).map(function(key) {
    var item = MODES[key];
    var button = action(item.title, function() {navigate(key);}, false);
    var caption = textLabel(item.description, 13, P.muted, false, true);
    var tile = col([imageWidget(ART[key], '354px', '152px'), button, caption], {
      width: '370px', margin: '5px', padding: '7px 7px 5px',
      backgroundColor: P.paper, borderRadius: '9px', border: '1px solid ' + P.edge
    });
    return tile;
  });
  var start = action('Ingresar al panel', function() {navigate('anual');}, true);
  start.style().set({width: '210px', margin: '12px auto 0', padding: '5px'});
  rootView(col([
    institutionalHeader(),
    col([row(tiles.slice(0, 2)), row(tiles.slice(2)), start], {
      width: '790px', maxWidth: '100%', margin: '11px auto 0', padding: '0 0 13px'
    })
  ], {stretch: 'both', backgroundColor: P.page}));
}

// Validación del ensamble
var EDGE_RADIUS = 60;
var EDGE_PAL = {
  omitted: '#F48CAC', falseForest: '#FFCA60', band: '#72E2F3',
  borderBar: '#AE3E58', otherBar: '#538976', danger: '#8E2441'
};
var EDGE_FILTERS = ['Hasta 60 m del borde', 'Más allá de 60 m', 'Todos los errores'];
var IMAGERY = {base: 'Satelital · fecha variable', landsat: 'Landsat del año', sentinel: 'Sentinel-2 · 2020'};
var auditView;
var auditSelection = {code: 'VI', year: 2020, filter: 0, imagery: 'base', band: false};

function validationViews(active) {
  function open(edges) {
    if (!auditViewActive) {
      var request = currentRequest();
      if (request.code !== 'ALL') auditSelection.code = request.code;
      auditSelection.year = request.year;
    }
    showAuditPanel(edges);
  }
  return card('Vistas de validación', [
    action('Resultados del ensamble', function() {if (active !== 'ensamble') open(false);}, active === 'ensamble'),
    action('Bordes del bosque', function() {if (active !== 'bordes') open(true);}, active === 'bordes'),
    action('Landsat V3', function() {if (active !== 'landsat') showPanel('validacion');}, active === 'landsat')
  ]);
}

function edgeAudit(code, year) {
  return AUDIT_CASES[code + '_' + year];
}
function selectEdgePoints(audit, filter) {
  return filter === 2 ? audit.puntos : audit.puntos.filter(function(point) {
    return Boolean(point[2] & 2) === (filter === 0);
  });
}
function edgePointCollection(points) {
  return ee.FeatureCollection(points.map(function(point) {
    var omitted = !!(point[2] & 1);
    return ee.Feature(ee.Geometry.Point([
      point[0] * 30 + 15, TRANSFORM[5] - point[1] * 30 - 15
    ], CRS), {
      marker: {color: '172921', width: 1, pointSize: omitted ? 7 : 6,
        pointShape: omitted ? 'triangle' : 'circle',
        fillColor: omitted ? EDGE_PAL.omitted.slice(1) : EDGE_PAL.falseForest.slice(1)}
    });
  }));
}
function edgeBand(year, geom) {
  var source = ideamRaw(year, geom.buffer(90, 1)).reproject(GRID);
  var forest = source.eq(1).unmask(0);
  var other = source.eq(2).unmask(0);
  var kernel = ee.Kernel.circle({radius: EDGE_RADIUS, units: 'meters'});
  var boundary = forest.and(other.focalMax({kernel: kernel}))
    .or(other.and(forest.focalMax({kernel: kernel})));
  return boundary.selfMask().clip(geom);
}
function edgeImageryLayer(year, key, geom) {
  var range = [year + '-01-01', (year + 1) + '-01-01'];
  if (key === 'sentinel') {
    var sentinel = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
      .filterBounds(geom).filterDate(range[0], range[1])
      .filter(ee.Filter.lte('CLOUDY_PIXEL_PERCENTAGE', 85))
      .map(function(image) {
        var scl = image.select('SCL');
        return image.select(['B4', 'B3', 'B2'])
          .updateMask(scl.eq(4).or(scl.eq(5)).or(scl.eq(6)));
      }).median().clip(geom);
    return ui.Map.Layer(sentinel, {min: 0, max: 3200, gamma: 1.2}, IMAGERY.sentinel, true, 1);
  }
  var landsat = ee.ImageCollection('LANDSAT/COMPOSITES/C02/T1_L2_ANNUAL')
    .filterDate(range[0], range[1]).mosaic().select(['red', 'green', 'blue']).clip(geom);
  return ui.Map.Layer(landsat, {min: 0.015, max: 0.26, gamma: 1.2}, 'Landsat · ' + year, true, 1);
}
function edgeLayerPanel(points, band) {
  function key(mark, label, color) {
    var icon = textLabel(mark, 12, color, true, true);
    icon.style().set({width: '16px', margin: '1px 4px 1px 0', backgroundColor: P.dark, borderRadius: '2px'});
    var name = textLabel(label, 11, P.ink);
    name.style().set('margin', '1px 0');
    return row([icon, name]);
  }
  var omitted = points.filter(function(point) {return !!(point[2] & 1);}).length;
  var keys = [
    key('▲', 'Bosque omitido · ' + omitted, EDGE_PAL.omitted),
    key('●', 'Falso bosque · ' + (points.length - omitted), EDGE_PAL.falseForest)
  ];
  if (band) keys.push(key('▬', 'Franja · raster del proyecto', EDGE_PAL.band));
  return keys;
}
function drawAuditMap(recenter) {
  var s = auditSelection;
  var map = auditView.map;
  var key = [s.code, s.year, availability.ready].join('_');
  var cache = auditView.layers;
  if (cache.key !== key) {
    cache = {key: key, images: {}, points: {}};
    auditView.layers = cache;
    if (availability.ready) {
      cache.geom = regionFor(s.code);
      var outline = ee.Image(0).byte().paint(ee.FeatureCollection([ee.Feature(cache.geom)]), 1, 2).selfMask();
      cache.outline = ui.Map.Layer(outline, {palette: ['F0FAE8']}, 'Límite de la UOF', true, 0.86);
    }
  }
  var layers = [];
  if (cache.geom && s.imagery !== 'base') {
    if (!cache.images[s.imagery]) cache.images[s.imagery] = edgeImageryLayer(s.year, s.imagery, cache.geom);
    layers.push(cache.images[s.imagery]);
  }
  var showBand = auditView.edges && s.band && !!cache.geom;
  if (showBand) {
    if (!cache.band) {
      cache.band = ui.Map.Layer(edgeBand(s.year, cache.geom),
        {min: 0, max: 1, palette: [EDGE_PAL.band.slice(1)]}, 'Franja · raster IDEAM del proyecto', true, 0.72);
    }
    layers.push(cache.band);
  }
  if (cache.outline) layers.push(cache.outline);
  var filter = auditView.edges ? s.filter : 2;
  var points = selectEdgePoints(edgeAudit(s.code, s.year), filter);
  if (points.length) {
    if (!cache.points[filter]) {
      cache.points[filter] = ui.Map.Layer(edgePointCollection(points).style({styleProperty: 'marker', neighborhood: 10}),
        {}, 'Errores de la muestra auditada', true, 1);
    }
    layers.push(cache.points[filter]);
  }
  map.layers().reset(layers);
  auditView.mapTitle.setValue(ZONE_NAMES[s.code] + ' · ' + s.year);
  auditView.legend.widgets().reset(edgeLayerPanel(points, showBand).concat(
    points.length ? [] : [textLabel('Sin errores en esta selección.', 12, P.muted)]));
  if (recenter) map.setCenter.apply(map, AUDIT_VIEWS[s.code]);
}

function edgeRate(errors, total) {
  return total > 0 ? 100 * errors / total : null;
}
function edgeBar(caption, errors, total, color) {
  var rate = edgeRate(errors, total);
  var track = col([ui.Label('', {margin: '0', height: '5px', width: (rate || 0) + '%',
    backgroundColor: color})], {stretch: 'horizontal', height: '5px', margin: '2px 0 1px 0',
    backgroundColor: P.mint});
  return col([textLabel(caption + '  ·  ' + pct(rate), 12, P.ink, true),
    track, note(formatNumber(errors, 0) + ' de ' + formatNumber(total, 0) + ' puntos')], {
    stretch: 'horizontal', margin: '1px 0 6px 0'
  });
}
function edgeComparison() {
  var a = AUDIT_LOW;
  var box = col([title(a.casos + ' casos bajo 0,60', 13), note('Error en el borde ' +
    pct(edgeRate(a.erroresCerca, a.cerca)) + ' · fuera ' + pct(edgeRate(a.erroresResto, a.resto)) + '.')], {
    padding: '8px 9px', margin: '1px 0', stretch: 'horizontal', borderRadius: '4px', backgroundColor: P.mint
  });
  return box;
}
function renderEdgeResults(a, s) {
  var info = card('Concordancia con IDEAM', [
    textLabel('Kappa ' + formatNumber(a.kappa, 4), 24, a.kappa < 0.60 ? EDGE_PAL.danger : P.dark, true),
    note(formatNumber(a.n, 0) + ' puntos de prueba · ' + a.bloques + ' bloques de 6 km'),
    edgeBar('Hasta 60 m del borde', a.errorBorde, a.borde, EDGE_PAL.borderBar),
    edgeBar('Más allá de 60 m', a.errorOtros, a.n - a.borde, EDGE_PAL.otherBar),
    note('Bosque omitido · ' + a.omitidos + ' de ' + a.bosque),
    note('Falso bosque · ' + a.falsos + ' de ' + (a.n - a.bosque))
  ]);
  var history = REFERENCE_YEARS.map(function(year) {
    var button = action(String(year) + ' · ' + formatNumber(edgeAudit(s.code, year).kappa, 3),
      function() {auditView.year.setValue(String(year));}, year === s.year);
    return button;
  });
  auditView.summary.widgets().reset([info, edgeComparison(), card('Kappa por año', [
    row(history.slice(0, 3)), row(history.slice(3))
  ])]);
}
function auditedMetrics(a) {
  var noForest = a.n - a.bosque;
  var tn = noForest - a.falsos, tp = a.bosque - a.omitidos;
  var fp = a.falsos, fn = a.omitidos;
  return {
    n: a.n, n_ref_no_bosque: noForest, n_ref_bosque: a.bosque, tn: tn, tp: tp, fp: fp, fn: fn,
    kappa: a.kappa, accuracy_pct: edgeRate(tn + tp, a.n),
    precision_forest_pct: edgeRate(tp, tp + fp), recall_forest_pct: edgeRate(tp, a.bosque),
    f1_forest_pct: edgeRate(2 * tp, 2 * tp + fp + fn),
    precision_nonforest_pct: edgeRate(tn, tn + fn), recall_nonforest_pct: edgeRate(tn, noForest),
    f1_nonforest_pct: edgeRate(2 * tn, 2 * tn + fp + fn),
    commission_forest_pct: edgeRate(fp, fp + tp), omission_forest_pct: edgeRate(fn, a.bosque)
  };
}
function renderAuditedValidation(a, s) {
  var m = auditedMetrics(a);
  var kappas = Object.keys(AUDIT_CASES).map(function(key) {return AUDIT_CASES[key].kappa;});
  kappas.sort(function(left, right) {return left - right;});
  var middle = Math.floor(kappas.length / 2);
  var median = (kappas[middle - 1] + kappas[middle]) / 2;
  var overGoal = kappas.filter(function(kappa) {return kappa >= 0.80;}).length;
  var tokens = metricGrid([
    metric('Exactitud muestral', pct(m.accuracy_pct), 'Aciertos en los puntos evaluados', P.forest),
    metric('Kappa', formatNumber(m.kappa, 4), 'Concordancia con IDEAM', m.kappa < 0.6 ? P.loss : P.dark),
    metric('Puntos de prueba', formatNumber(a.n, 0), a.bloques + ' bloques de 6 km', P.turquoise),
    metric('Mediana de las 40 pruebas', formatNumber(median, 4), overGoal + ' de 40 en la meta de 0,80', P.blue)
  ], 4);
  auditView.summary.widgets().reset([
    card('Validación del ensamble · ' + s.year, [tokens, note(validationText(m))]),
    row([matrixCard(m, 'Ensamble'), classAccuracy(m)]),
    card(null, [note('Muestra de prueba por bloques, comparada con la cartografía Bosque No Bosque del Geoportal del IDEAM.')])
  ]);
}
function updateAuditResults() {
  var s = auditSelection;
  var a = edgeAudit(s.code, s.year);
  auditView.download.clear();
  if (auditView.edges) renderEdgeResults(a, s);
  else renderAuditedValidation(a, s);
}
function imageryOptions(year) {
  return [IMAGERY.base, IMAGERY.landsat].concat(year === 2020 ? [IMAGERY.sentinel] : []);
}
function updateAuditControls() {
  var s = auditSelection;
  if (s.year !== 2020 && s.imagery === 'sentinel') s.imagery = 'landsat';
  if (auditView.imageryYear !== s.year) {
    auditView.imagery.items().reset(imageryOptions(s.year));
    auditView.imagery.setValue(IMAGERY[s.imagery], false);
    auditView.imageryYear = s.year;
  }
  auditView.imagery.setDisabled(!availability.ready);
  auditView.band.setDisabled(!availability.ready);
  Object.keys(auditView.priorities).forEach(function(code) {
    var active = code === s.code;
    auditView.priorities[code].style().set({backgroundColor: active ? P.sky : P.paper,
      border: '1px solid ' + (active ? P.skyLine : P.edge)});
  });
}
function updateAuditAvailability() {
  updateAuditControls();
  auditView.status.setValue(availability.message);
  auditView.status.style().set('shown', !!availability.message);
  drawAuditMap(false);
}
function edgeMethod() {
  var kappas = Object.keys(AUDIT_CASES).map(function(key) {return AUDIT_CASES[key].kappa;}).sort(function(a, b) {return a - b;});
  var middle = kappas.length / 2;
  var method = 'Ensamble ponderado por bordes con umbral de 0,50. La mediana fue ' +
    formatNumber((kappas[middle - 1] + kappas[middle]) / 2, 4) + ' en las 40 combinaciones.';
  var source = note('Cartografía Bosque No Bosque del IDEAM');
  source.setUrl('https://visualizador.ideam.gov.co/gisserver/rest/services/Superficie_Bosque/MapServer');
  return card('Cómo se midió', [
    note(method),
    note('Un punto está en el borde si un píxel de la clase opuesta se encuentra a 60 m o menos en la malla del Geoportal. La franja opcional usa el raster IDEAM del proyecto y puede diferir en el mapa.'),
    note('Landsat y Sentinel-2 sirven para revisar la imagen del año. Las tasas y Kappa proceden de la muestra ya evaluada.'),
    source
  ]);
}
function prepareAuditedDownload(s) {
  var a = edgeAudit(s.code, s.year);
  var rowData = auditedMetrics(a);
  rowData.uof = s.code;
  rowData.anio = s.year;
  rowData.modelo = 'Ensamble ponderado por bordes';
  rowData.bloques_6km = a.bloques;
  rowData.n_hasta_60_m = a.borde;
  rowData.errores_hasta_60_m = a.errorBorde;
  rowData.n_mas_de_60_m = a.n - a.borde;
  rowData.errores_mas_de_60_m = a.errorOtros;
  auditView.download.widgets().reset([
    csvButton([rowData], 'Tolima_Validacion_Ensamble_' + s.code + '_' + s.year, {token: generation})
  ]);
}
function showAuditPanel(edges) {
  generation++;
  requestInProgress = false;
  lastRun = null;
  activeMode = 'validacion';
  auditViewActive = true;
  var s = auditSelection;
  if (s.year !== 2020 && s.imagery === 'sentinel') s.imagery = 'landsat';
  var map = makeMap(null);
  var mapTitle = textLabel('', 13, P.paper, true);
  mapTitle.style().set({position: 'top-right', margin: '8px', padding: '7px 9px',
    backgroundColor: P.dark, borderRadius: '4px'});
  var legend = col([], {position: 'bottom-left', margin: '10px', padding: '7px 9px',
    backgroundColor: P.paper, borderRadius: '4px'});
  map.add(mapTitle);
  map.add(legend);
  var summaries = edges ? col([], {width: '276px', padding: '0 0 0 8px'}) : col();
  var method = edgeMethod();
  method.style().set('shown', false);
  var status = note(availability.message);
  status.style().set('shown', !!availability.message);
  var unit = select(UOF, s.code, function(code) {
    generation++;
    s.code = code;
    updateAuditControls();
    updateAuditResults();
    drawAuditMap(true);
  });
  var year = select(REFERENCE_YEARS.map(String), String(s.year), function(value) {
    generation++;
    s.year = Number(value);
    updateAuditControls();
    updateAuditResults();
    drawAuditMap(false);
  });
  var filters = select(EDGE_FILTERS, EDGE_FILTERS[s.filter], function(value) {
    s.filter = EDGE_FILTERS.indexOf(value);
    drawAuditMap(false);
  });
  var imagery = select(imageryOptions(s.year), IMAGERY[s.imagery], function(value) {
    s.imagery = Object.keys(IMAGERY).filter(function(key) {return IMAGERY[key] === value;})[0];
    drawAuditMap(false);
  });
  var band = ui.Checkbox('Franja IDEAM de 60 m', s.band, function(value) {
    s.band = value;
    drawAuditMap(false);
  }, false, {fontSize: '12px', stretch: 'horizontal', margin: '0 0 4px 0'});
  var priority = {};
  var shortcuts = ['VI', 'II', 'IV'].map(function(code) {
    var button = action('UOF ' + code, function() {unit.setValue(code);}, code === s.code);
    button.style().set('margin', '1px 4px 3px 0');
    priority[code] = button;
    return button;
  });
  var methodsButton = action('Cómo se midió', function() {
    method.style().set('shown', !method.style().get('shown'));
  }, false);
  var resultsButton = action('Ocultar resultados', function() {
    var visible = summaries.style().get('shown') !== false;
    summaries.style().set('shown', !visible);
    resultsButton.setLabel(visible ? 'Mostrar resultados' : 'Ocultar resultados');
  }, false);
  var geo = edges ? [inputCaption('UOF prioritarias'), row(shortcuts)] : [];
  geo.push(inputCaption('Unidad forestal'), unit, inputCaption('Año de referencia'), year);
  var layers = edges ? [inputCaption('Puntos de error'), filters] : [];
  layers.push(inputCaption('Imagen de fondo'), imagery);
  if (edges) layers.push(band);
  var download = col();
  var bottom = edges ? [resultsButton, methodsButton, method] : [];
  bottom = bottom.concat([action('Exportar resultados', function() {prepareAuditedDownload(s);}, false), download, status]);
  var controls = col([
    card('Área de análisis', geo), moduleSelector('validacion'),
    validationViews(edges ? 'bordes' : 'ensamble'), card('Capas del mapa', layers)
  ].concat(bottom), {width: '238px', margin: '0 9px 0 0'});
  var viewport = col([map], {stretch: 'both', height: edges ? '560px' : '389px',
    border: '1px solid ' + P.edge, margin: '0 0 8px'});
  auditView = {map: map, mapTitle: mapTitle, legend: legend, summary: summaries, status: status, year: year,
    imagery: imagery, imageryYear: s.year, band: band, priorities: priority, download: download, layers: {}, edges: edges};
  var content = edges ? [controls, viewport, summaries] : [controls, col([viewport, summaries])];
  rootView(col([institutionalHeader('validacion'), row(content, {
    stretch: 'both', padding: '10px 12px'
  })], {stretch: 'both', backgroundColor: P.page}));
  updateAuditControls();
  updateAuditResults();
  drawAuditMap(true);
}

// Imágenes institucionales
var ART = {
  "ut": "data:image/png;base64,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",
  "fif": "data:image/png;base64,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",
  "anual": "data:image/jpeg;base64,/9j/4AAQSkZJRgABAQAAAQABAAD/2wBDAAYEBAUEBAYFBQUGBgYHCQ4JCQgICRINDQoOFRIWFhUSFBQXGiEcFxgfGRQUHScdHyIjJSUlFhwpLCgkKyEkJST/2wBDAQYGBgkICREJCREkGBQYJCQkJCQkJCQkJCQkJCQkJCQkJCQkJCQkJCQkJCQkJCQkJCQkJCQkJCQkJCQkJCQkJCT/wAARCACYAWIDASIAAhEBAxEB/8QAHAAAAQUBAQEAAAAAAAAAAAAABgADBAUHAgEI/8QAURAAAQMCBAMFAwgFBwoFBQEAAQIDBAURAAYSIQcxQRMUIlFhMnGBCBUjQpGh0eEWF1KxwSQzQ0RilKI0VmR0gpKTo/DxRVNVcnNGY4OEssL/xAAbAQACAwEBAQAAAAAAAAAAAAACAwABBAUGB//EADQRAAEEAAUBBQgBBAMBAAAAAAEAAgMRBBIhMUFRBRMiYaEUUnGBkbHR8DJCweHxBhUjM//aAAwDAQACEQMRAD8A+pybC5xyVK6J+049PtD7cenEUTSnlp/o/vw2Zawf5m/+1h444KQcVaulx3tdr9kP97CMwj+j+/HikY4KRggQhNrszSOTX3457+r/AMn/ABY4KcNnY4MUgObqpAnXH80ftwhOVY3at8cRCu2OFOX54sNCouKmfOC+jF/9rHqZ6yklTIG9vaxWLdA3tiRHUFMA+ZJwWRvRBnd1Uo1Ej+h/xY5+dD/5P+LDJGOFJwYYzohL39U+asR/Qf4vyxz88m9uw+Or8sRykY4Ui3TBCNnRAZJOqkmtr6Rb/wC3+WPPnx3rDI9Sv8sRCk+owyvfYnBiKPogMsnVWSK06oj+SWT56/yx4a6of1b/AB/liuY3Wrc7JP4YcLeJ3Ud7Kd7JW6lnMBH9V/x/ljk5iVa/dOX9v8sQi1jlTPpgxDF0QGWXqppzKof1Qf7/AOWGzmpSf6l/zPyxCUz6YZW16YMQQ9EDp5uqsf0sXcAQbn/5PywlZtWg2MAg+Rc/LFSpBB22OGVp3udz64MYaH3fulnET+99lenNbiUBRgWubD6T8sNnOCx/UP8AmflisDY7Fv11H7/yw0poYtuHh5H3UdiJ+HfZWpzosf8Ah4/4v5YX6aq/9P8A+b+WKcsgnHCmQMH7NB7vqUv2nEe96BXac6uKUEinbk2A7X8seKzstJsacLjb+d/LFCWt8eFFuYHxxfssHu+pU9pxHveg/CIjnB8J1CmBSeV0vXAPkdsMnPSwbfNu/wD8v5YoFJFrWw0rSkYsYSDlv3/Ko4qfh32/CJnM7rbAvTtyAbdr5/DDRz+sf+Gf878sUMpNnlAcxYbegGGS3fFtwmHrVvqVTsViL0d6D8Ij/WAr/wBMH/G/LHn6wVD/AMNH/G/LA2WbdMc9l0tgvZMP7vqUPtWJ970CJkcQtSrKpwSPPtb/AMMJ3iGGz4KeF/8A5bfwwLmOr9k/ZjhTNtiLYnseH931Kv2vE1/L0CJv1kK/9L/535Y7RxCecBKKQVW52e/LAkW/TCK1pTp1WHlbFnB4fhvqVBisRy70CMmOIAWsB+nlsdQlzUf3WwS0+ox6nGEiMslJ2IIsUnyIxkandJvqP24IMhTlIrZjpUSh5pWoX6jcH9+MuJwLAwvZpS14bGPLg15u1o2FjzCxx11lW1qpGmpaUPrkj92KleZ1gbHEXiTJ7rFgq1abuLH3DACitkHQo+I3t5nHAx2NkjnLAdNF1cLh2PiDiEdv5wdb5HEB7Pb6FW1n7sBTlbaculS7EbE+uKqRVWl6tKwLA323G+Bix7zyjfh2DhHrvECWn+kI+AxFd4jTgPC7v6gYzqRVSlSzqSlCR7S+QHuxDkVcuNrS0FJcAG6hz67DHVgxd7rlzsA2WjOcTaikH6Yjy8IxDd4pVJKdQkkj/wBgxnEmrE3AU2jSL3v6b7Yq360W0BYc1KuDZSdJI36Y6kWJYeFx5y4bFaa/xZqqDbtx8EjbEGRxeriSdEhP+4MZhInypTnaR0koFkkW3BPUjaxxAenPtPFBkI1G97EWuNvPn0xsbiYhuAua90pOjitHm8ZsxISdMpH+4MG1M4kz2aVAD69T6ozbjhJt4lDVy/2hj5wky3JD3ZI1rWtWi5Nhc7fxwe1upoE2SlspcSystJQk3sE+Ef8A8434R0MzqLRQWDFSzwNDg4knzWsHibItcL57Gy74ZPEp428ar8/5z+GMd+ctKzdWhJSCVbJKdvLCVUFOJ1thxwbgEdd8dDusOOFh9vxR5Wuu8R5Z/rCk9fbxFHEeRHUS0shR5+M7/bjIjUlBYCnCkWuRccsdGetDZUVXF7C429NxgsuHGlITisTva1VfFGa2vUHVauviJxEf4t1NNwhQI63/ABxmSp6k6braSSdk8yfhiPInquP2SOZ2v8cXeGH9IVCbFnZ5Wu0DifU5SZr77xCGw22lKRfdRJ5+5OLBziPKcIGtdrftYyyhTgjL61hLylPzD7CdQIQ2P4uY6k1IsDSpSkLI2IAAv5b4yd7BnPhC3AzhgBcVpTvEioDfvSwLWskjER3iDMU0Wu8OlJPJSzjN2qz24WpwpUyB7SB9+37sMvTnG1W06ARZJG/3YaJYQayhKcZj/UVoE7iLmBKUBqSVIBuUeY8ieeOWeJDiG1IKXWyr2kpcJBwAomLIPbFTbQVpudNx9h26fbhl2e21qShYKyNha1/jfBd/CNAAhyzXeYrQHOKk5poNoDwSBt48V0ji5V9OltZT6k3wDOzFqSrdOlN7rNtj1GK16StxtRSQVG9jf8sT2mH3QjEMx/rK2tniTUIsOC066pbvdm1qKiNyoauVvJQw4OJsw3AcG/UgG33bYzmtzuyq70cJ1JZIYTpSd9CAjf8A3cQl1FTdgkKJJ5JAvyudun54jJICBbRaF7sQHENcaWmL4iy9QIlLuOXj2xy9xDkuJLipDwVbYA6QfgMZiupkW7Rok+ZB2P24TcwvpJQCSmwV0sfeeWHB8G9BKPtHvI/e4g1eSjQXlBI5Aix+7njyLxAqsVGhT2sA359fvwBrlFq6XFKBFtr3J+zDK6kNRBc5G3M7/ZizLDVABW1k12XG/itCe4pVQHXZn3W2+zEYcT6rMkMx2ktBTziW72va5A/jjP5M0aNVwhB2vbnjnLjyX8xwQnXpQ92lhyOgFXx9nCXzxAaNC1RxSuOritKm8RqkqS+W5WkdouxFjtc254gpz5WW2lNIqcggnmQkke4kXwGErKkoRHVqUnxWSSE78yffiI5MU88Y6ZKibXvp2+GKbiI6oAKGKS7Lj9UYM5yq0WSt9uoytaiNepzUFe8HbDdWzrV6qhKX5zhQkggI8ABHXw8zgTEgNo0nsyb2ud7nHpkKcAOqw3AIvv8ADBHFMu6CoYd1VZVm5W5xXY1GZbVc3dUPjzxYUzOVbpCAiNUHi0T/ADbvjF/jy+GBRTwUSVlRUgDV54QmOqtpOrV7N+VueLdi2kaohhnA6FHp4m1vYAtlfqTb7MQZPEevOAoMlCQDeySQftwIuyH1JCkpGk9bW/j6YbC1LSAp3Uo+l0jCzimDWgmjDuO5P1RO3xJrDJIC9Y5nWSoffg74I5yqlb4kw4slxAZVHfUUJTzIT588YupwNgqCQpXT3898aP8AJ1W7+tOCFABJjSORv9TzxkxeLDo3DyWvCYbLI0+a+usLCwseZXp1nfGN9tiBTVLUBd5YFxe5sMZCuYht/d7xbmxSByHTnjUOO1QFOp1IdLiG0l9epRTc20jljC0VF9aHnnJDTUd0myk7KV5Cw88eY7QjJxLjxp9l08PLljAVy3UF1HUqyUWBspZ8OrmOm+IsmqsxCoyHC42v2b7avd5D8cV7VTaTFDae3jsuEpUsqBvtYmxxFmS6HFDCQ0qWtH0ilLJ0K35dfLCGs8VUfl+UMk1heSqpELxdXICCsEWbub7ct/huMQRUX5SS7HaeBAVdrobdSo+vljqy49SW4hDRdDZWXyskNJPS29jbYdd8RanMfFMadfmmKl1skBFyVC/O979MdCJ2wb+/Rc6Z/VKPNTKU++/EUOzG63HCELFjt9xxGEqcjW8600tiMpRSW1WDhsNgT9W37scNpqk6luyGlB3tbFJLZWdFjud7Ac+m+OZMkQIcSU8vtpkhrZttfhSm1gUpNgNrfYcae/1yjXiv35rnSC912uZPCzIDcRgulILbrtiBb+F+XvxXqktvMKLbbi0JWVKUygX2J3JItblth6l0BstioT5Opd1OBAICUKtsCTzO9/T44ZnuMVCBpY7FltlwJCLKIcSeqiPrXv8Ab0wwTtzZW61z+7pBZ1T9BZEzNFMMouMNofQ6QXBcpT4zcW52Ty+/FpUasHmPoFpfckKuSFb3UbnkBzucVuVo0WPKkVByUHQzDecW2V3udBbFvLdzD0pcluntOxEois6lLS5o8SkG9jzPh5/bjsYCfKL866Lm45gcWhOokxI63FvupVICUHZJJCj0FzbYYanVV91tt5xJSgIBQ3y1+pHP/o4dbYZpcVqoyCVy3rAW+rfcEJIuOu59NrYbEqDAgPS1OpkS1hKgNYOgj1PXfpfDndoa20E8fvQLKIBa6iQirs5coONqtcNpTsB/aFthj1+Wsq0tK7wApRDaFXCR69evIc8eN1pciMl6oLajs6NaRzKvFyAvf44iw5kdmQ4uErutgnUVAKKU6tjzuSdthjKcdKSS7cfRH3N7hPJfS5ISy480y4r2tSfFy5AD4YYkOMpADjjSUXN0ovYWvhPVGCh2SsoS6llV1oJIve4KlKO6jsNh92+I0qWiX2A7Bblua9ACTb6pBPTzO3PFjGvJ5ATGwURaL4FQQzlilBU5uKmQt91CFKtqBdCNVh/7OW3XyxUS5bTveEQk97abCtXM77EXJ5C4PLnbpi5EF6RCpgfYioWintKcefdA8KlFw2A3Ht9MQq0+mKKkYlXhiK2bdyQgq0BXUkcz92MjMe3vC0HX038gf7Louw3hukzCYtTky5CVsnVpKTcW23taw9evQYdpzoqoU9EbcCUAJccWdW5HIq6WG5sOmKZuEuo0oOy66ClpQSEp8RSSNXnyAHP0OLCKiTmMhlT649NYcCkFKSSAeQOk87Drhk2LcLOb70PyljDN6LoRGg7oenNySVW0JWOfMc/L/vivkPRkvusi5VcKUUoJ07XOpXX4YkvO0xiOpqLBdbUHAlbxGpaxe/qADbl0xKbhNSWzKnMpgU0pS+14yHFEAnf7B03+OB/7JzRbyfT7K24QE0FVPzQkBpTkdZIKwhAKwk9L+X2Y6pS2ahWoMdCilL0hpvxJ0jdY955X35Y8eRS6W+2Etl519BUHTYatQ2FuZFhfp06nHeVxozBClyHyDGQ7JcsbhQQhShe177gG3wxYxmba01uGAT8muInSZMpx9tpEl9xab+0LqJAAAxXsTmO+PNtlRdJI8JV4ztck72F8ETVDarrTj+qe33JpSlBCUuOuEjawAsgC198UxKaDLRFiRFyJDy0ulDqySlJ6KA6/DpjTFjw4ENu+n+Up2DrxHled4Gpwt9rJST7CUW26+vlvjuNKacWEtoSh1Qspom19+p5HEdKlSkLep08KlqUoLitMkhu9+R9wJ5cr4tHcjVinxkzXXlyJLylaO6q1AEX5C17kfHDTjmt0c6iqbgHOBIFgJntFI1tNSI5c0XLgVfTbmPh/HHiJILHbKci6EnUlZIGoc+XP/viVlikyXnO6ORZD0Q6WZik7BThB8BUndIFx6n1wWv8AD7KsVlxxtp/S2SEJC9S1LT4SkEgXFzb34TL2ixrsrja14fsh8rM7dPis/kPFQVrabUE3UlQc8J9bE/AY4y+8y3UZMlcxttMeJIWEgarHToBHxX1xOzOmHSaiqMiXLEZtvtCOzAKbXsg73HOxw/w+paaxJntxqe0ntWWmipxBWhJW4Dc28tH2nB+1+DNx+9VTMEQ/JudlTyaywhDTbLzq7nxKWdPUb2Hw+zDkaRHQtTCSFOqXzOxIv+4XwfSsowKRTHX5VPgSpTeuSCApCXEAhJQUqIIsbbbE4qsiLptRVJSqiSZMzcpkoS2kIJvpQSRbexAJ5WHrgP8AsWlhcwGgnnspwkbG80ShJclK3Vp7sBvYu/VG9hbHokxnyjsyUFSbXCCo39/IYteJtUXMqS4Mc9lEiBPaNNm+hW9wUge0CTvhx1jMeVaGyW45jR0qCXH2iFFRULhJ63sq246+mDGLtjXbE8WluwID3AWQ3cgKkVEWZTTRQVuqTdKABv6+fnz8scIZBdUVKiuFxPi0q3Sry/6/jgsjUODAoBkqZRPnPNduJCjpLSSRySTYWJ+OKtrhrOkNplSJkOnMmygltwKK0/tJubG1xfcdcU3HNN26k13ZkgqhZOvwVGpuzhKkaUoFik7AHpv0+/DimGnWCGQOyJtdarcva+++J1Ypr9KJLMoymiEqYKWPoybWBJJ9q/TflvinV28hSoyn0plrFxZKhpvt7hsL+e/rixiS4XaS/ClhoheFtLy1B7tG0kFWpQ0hA5Da+NO+TezHRxTp3ZvLXpiyggE3v4Nz6YzaelmIwVJkNTH1WCW1KISNjuR1JvjSPk6uPHi5TkqQylsQpNgFeIeDqBtzvywJxBcNNkccVOFr7BwsLCwpdFYv8pZx1qlUJTT7TREl24cOy/ANrWN8Y9UH24jto78YFpBNlpSlANtrActz78ax8qCFIqEDLUeKFh5Ut4hQHhRZA3UemMMdXS3am404lyVJaSCEhAGtfLmrfy6C+OB2i0Gb5bfTdGJKFLiVX3YclTCmGHXnRs6hFgSbE2vsRfHUaOtttyXVXo6ICdQLKDcrUdwABsN9r/jfFDHQ8/WRGCHWCwkuu9rdV0pt5na+w2Nt8SMy1MlbKojbThZSErU22AgG+wCb29PXCnR+JsbORqf3QJLpeVJdrj9TdJiqcYW7dKWk27JCE238/s8/XE0OU6nxUVSorcnOq2SpwaCgBXIpVz5e7FExFriCHnZUeDHDQOp1wJ0JPLSlNzc89vicXNOrMOYyjTDblPtnsm5FQJ+kc6EA3AG+w36dcBOA0Du9RzR/ukF97qnqWbJ1anBqn9vZto2S1dJWB9Y2H34ravT5UtCHHJ3eJhSFqYdNnBcX0gHmbc8aBOnRaLAeaQzFivqB2hi3aq2Niq1023NvW18CCFxZ0eVUVOLZ1K7NwFYcUPM7jwjnYdcNwmKFZo2ZQNBzf75JMg13VOcxOqiRKcuMVdmvs+w3KyDa+3qelsd1wGPHjMuFhpxw6+zbb0NNi9gL/WtY354lioxnZ6I1NcipCvpAstEq1D6ytudr74i1h5moTWocRpxxhgBKSl65sB4jvsMbWvp4ptDUlBorbKEKbTKXV5Za7cPBiO2pJASUqWXFEnoLNYfSzLzE5TYZlIQ4/qWWwTcJBNzcAi1gbDp8ccsvd5ykEIdEVEioKAQ0PEeyaSEoAHtbuYdo80xqVKVGLcMttBt9xQs45Y+xz2BIvb9+NJme2PMKzfn94WHEgZ7PC8l06bVJa5khaW6etJV3h7UAUosAAqxuf7N+u+HJk6khSIVGjNPKul1HbgISjbnuTex+PpsMOVvMEHMsmmUintBpllIQG272UVX1WSja17k33ueg5OfNMmDTpEBnsIyQFuOvaE+K42Sk3v03PLcDyxhdiDTTN4TwNhXU1uUBZWiHRDkZlm9k3Uorjt/G494OyTc7AfWVtyGLuDTIz9PcpcKzS1tdoXZeltSik72VuTa1wkb4q8vQo9Lm9tOSkPNMB5EVJUoFVhYrNvX2QeuJTeYW6tKkwWIKW3pKLtpjospTieW3kB0G25vfDZ5nl2VmrG10A/z+/FPLdKGyYpcGm09Lq1rcleIqDigEp8tKQblSvK42ve2KmrTJVWmmNDDzaI979pdsJHMld+pPPzxawqSqDMSw/KbU7bV2bIPgVfnq5Aje5t1w0mVHq1bgUOnR0ojuOtNLXtrcJUAVKURt+7BtkuQkanqdgpGLde6LlRobuZ3oEeU6+6y23GcLSd06EtthINj4QRuNgN73xUsuQp+YZVIVrpjaipC3GwCp3wkEq5X9B7sWLU+NHzo4iD25XNeccLgfIQgFat7W3TYj3k9NsSWqXChS36pUZMRlCFFQQGtThsrxK1XsNrC5O+Oc+cNe5xJ1GnW/guwIgRwoDzuV25CIC+8KajshC3Vp7NO1uQ6qPM73+GOJT0OVBLdPD0dlCSkR4vhL4WQLm3O9gd97fDE8opeYa7ZpUlxLviSltrU2q5t5k3tb6tt9x1xdUZtxtqTInPNuNFJQhlK0gkJ2IItZA3G22FyYju2hxu9NCftooIQQbG/KE6HRX4EdudV1hlm4UzFdSVHbfV6bHr13OI9aqMivC4Q5Hip076A6VpG5JIGlPMbYv6TUl1hD6XaWltCApbo1EaUg+EEb2ASeWK2tP0iZT4a2Zklki4X3Y9i2q3JsevPf15YcyRzpi6QeLy2H75q+5aG2DoheQ61UHVrhFlo6buzHFnkeY1EWHMCwscWeV2mJrNSRSESAEQHGlSl2TcqKEDfofEdsVz7vzpQm4cCIy0yhV1uuLUbWPL13I8ycWFBvFpNUTC0sJb7uwXlJ2IK1LUbe5of9HG5rum46+XX8LN5oiy82jKDne1d4dlrXqcDijqUjlqFtrG9rbcseU6l1SqVRyeIz7bElKnWXJSrK7NIFgm3VXlispWdBIaU/KCJjtiyoOtXQ1dQsr16YNZVPR8xvuKkOPNyCn/Jyrs07bEge71xkmmfG45xqdP8AS1xRh401A1r9/smqXlPKsyp/N6VVKZNSjtSEx1BOpV0m+lQ9OuDYZOpMiGzFeddDLSkhl0qDboUCfCCbn2RbnuARjNcsZrzLR6pMDNLkz4yVKUyX7hKdKQjw8rje2NaNRYk01dbqMN9tkxyFxZASttQCrkWCtN7jbrY4ViDK0izp8V2cAIXMNMo/BRablOnUeOhUPU4u5Wl5HhcUDfmuwuqx5+npgVqUObPq85MKvLaJDaVANBaEnc3BOw2Njt54JPmSmVSmNxg0pxlxHbRQp9X0dgNViF8973AsLm3PGYTMjOCdIXGqjMSMy2oShEeUAlYv4S2Te1j5nngInAuJc76i1omaWtaGs08jXCos0ZMrXbIS5OTUHZCyAm9io+0RY9ALAYey5BzDl2mOriyGosh2a2HEubhaUNqUE2ANvbBxU1vLtdDcN5qeuY2tALLyrpKRa6bA8rb+eNM4d08RskiZIRGk1JEh6QEB5JVcaUiy+afYVfe3PHWfiSyHUg+VLjR4UPl8LS3ne1Nbr79YoaZFQgq7q/HPeHhpUorA/wDLI9CfT1xSZHqEB9t7vMWkJ7oCFzFNFMiyLbqSNt77K5+fqX5fzsarl1VRejAualJeQ0nVeyt0pJFrEW67X54EqoqiigTa1TnKZCeWtCmnYcNSZDAJuUrIVz87EDHOY7+TCKtdWRtFsua6F68q7mZSy2qovyZzhUpaO8Oh1J7ANBNrgi1uewJ6emPZ+RIc+C49BcnOw3LJR/LF6FW8WxNwDfz9dydsV+T8/wBPzA180PyRIcZBV2ssm71ja5CjYjfa/Tpti2k0Z+qVdqEuK2ILDfeU9l9GzcCwKUpIB5kHp9uIZJI3ZXkikxrIZGZmAEH7qoZy0zSZyprL6Y8lHtLDjj1/EBpO4FiLX5b9dsNvza+9UpPeMuNz4iXGkNoK/GRuVFJNupHu3GCqqJjIpkuUy+h1pptaR3eygkjppHO3UemAVmkyKNAUlOY234Dja3XmmyoFYXzKSgn9rqPfg458+rt/O/7KpohHQYNNzVf3QhmWRXJkjukyloYLSitLKlJQW0jYAC+9vTFQUSoSkvORpCllwKU3awPVIvb3e+2DuqxKjmnKkXuJbWylQQ485YvkJv7atAvYaTzxTssZlpa4zkMSJhLIYaUEXTYEm46Xte3lbHSjxAy5aF9Fw5cLbs2pB53VE6w/BqN5zLNOedbBS6tB03PSwP3+mNG+ThAjQOL9OQmWmU4uJKXrbVdBJQLkY9qctdQhNsrpLCZ6W9TaHx2qkm4BNgb3sb2we8JYERPEWlzWoiWnHIr6blgpUBo5XPIYCPF24Air0WiTs4NBe07ar6KwsefHCxvWVYL8rSoNw6Bl9DqnAh2Y5fQog2CAeeMBahyppVMc7Gi6Gi4l6SspU6i1vCPa/wC+N5+VwX00vKy245kIROdU430UAgbE4+cZoXmCuhY1rJb7V1FvEPMIBvvjl4tn/ppp1O/Tj8pD3eJW1LhnuTlQ0fOstbimlOIc8KWvM3IO5F9/L34qafU2EVJtuUlEWOysurbCyQsC5Avvc3tbpzxevimUSC0Cw5Hhrd1Ns6jrf2tqcUeR9BbrgIlVFs1RqSqJGeVtZptNkahy2HM8r+eMmGb3xfoaO37dJTt6RDWM0NSqiuOuB2S1kJUgvFAcTaw1m/5WOIsrMcqPSnm0LZhqS6Oy7p7Ow3N+vTn54oqpW/nVQIYRFlaSlamkWLpJ3BGFTKPUVIuYc2TFc9oMtlRNjz5G2+NTMGxrRmFVxuoeqdOYqm/Dj00q1mxCAPrXJO/rc3xKokhKmakmY4llbbACVOAkpsobADzJt9uI8HLVQqU5yyRBbjgqUZIUgpHlyvht2oQ6ZHegx4LTjywe2ffIWo77aSOQ/fhrgw3HGNea45VEA8apuk0qROcfWqV3dooJAQkrW8L8kpHMXHXbFzR8t1BCpC5DYiBbBIffOk2vb2L339R0x3laZDjU119xTkQq0pefDllLQT7KEj2RcbqPPDFQrMapKcmPKeajIUWktt6vFtfxEn3HzwiWWZ73MaKHwUJJ0RBNpEKLl6lx3Ki4JDTb8hPYtBsqUt4hKt9ybNjl92BSK1XakVQI7C3FukKWkC6iRcAk9Nj7sFMmrRKY+y2KetciNEisFx9WttI7FKykDnfUs4eyqzHnQp0+oSCw2ltS2ksHQbJIBO3Pc2t63w7v3wtcXC9qvr8AsshIedAq+nxYmWqS/OqE5S6pKacZDDISotgW9pXMHYctreeIMCj1+q0h+pNpZ7rewdfk2UG031ADlz6ny2xErkt6tviHS2g40VqcSEJCelrq8jYDBBBflIyumjMRKjMfdBY2jqShok7DkRz6388JkErWhw1e4i/IelV5ogLGYiyqmK/LqslKaNEflMtkL0lX80TvZStgd03tfEiJIVl6D3eLLKZ8lThecRZxLekmySoX2tzAxxFo7tEpkhbxh/SLssFxSXWim4JHLz+/rimhzpESnumO2pbDj5QHX0ahYi1r8vPrg6ElhurQR8/j8/JUAKIZsrvK4lLK50ns9CkqGojUVrsD4UggcgPLy3xZZbyzPpmY4k19pqHEEgyC47bUlCEle4vsARfErL+XTDTCnttAshKnG2uzIKyBYqUtWwHsnf4Y475OclVqoKVHccjRHkIjpcCwvWA0CAB01n3/AAxmZOXzkRkVz9f3XZUz/wCmiiPQWaPqrBqypiktFKUrT2d1m2lQtfYWuPOwxTxfn3MNQdjU9t5LEt1DZKbqHPpcXNySbDzxfR6ZGforSnm0vTUbBCgoXvyNja/QfYMECoKm4sFcKa/Re0UUrDbfj8J9pRVukGw5dMJdixFY3dtZGgrXYfhdR0YJ02TtKqkChO1HLUeU4KhJjJR26kBKSsWsgFI1IB5czy3wCz5T9P7duqP9uiS5pbQ0tRSLe0dYtc72vvyxPmZXaYntSnKvIfmLWVANslRSATuTfxddhjutZfYm05ia+5IhIGpXaOtlpJFt/Coc7jYDB4bI1wcXEg7mufLyQOznw9E5GlLkMyFTKkqnSJyeyajtnWgICbJ1W3BtblvsOV8MTizRaNJjvIclVBtoBx1Z+jbWeQRv7VrnECYDBYioZglMdp0utrbcKlO2AuNgCm/Xb1x64l+TSWpjlP7UynAFtpBta5urT16AHbphjmZXB16X5cf46lDZB3TrkGbWaeyhEhpZUyhLjTCBqTbcC5Ntx1vzx1Cy7mGNll1DdPkNKkTVahoOopbasAfS7n3Yl0rKdQYYeq76fm1jUC02saVK8tKTY2sQLnrjTMjzZMuDTqbUGVkyxIkmcq6mWfFpCVKta/g/dgosVlLmx04Dda8PAyV2R+iyVqhVdqntoVTHEoJSpSbm6+m33YLstyK7T6SKnU3xDpcZ4BMZh4h423A2+rtuL336YPJIegVSK27ZLLyQ4Vj6oAtZHx8rHl7sVecKK8/RlRW5rTMVJUtuKlAunSPZAHTr8fXAOxTZNHALaOzu6Bew6j7+ar8z5uo9apEOGYjkZjUtbDIeKARbVboUbknne452OK+dxGgVCiN5bkodCWkBoOpIBUB0ISLEDe+wvty3wBoy9WnZbPzpCnphxkAhLLKioBI8PIG1z54dYy4HGm0pVOb5PuhxnsyhBPK59ww/2aNo1N/BYJMVPmJI3FHThHWWMzV3LsYx5TbcmniyElvShSQU/VN9umxtgUmVSPTJ71XiVJyRHcJbIbQCT10r1E3SeXniAKhGjze7iQpxptK9TblwXF2335W3vtbDLVGRNjtpahFTTqy6THd1FJF7DfncWFumBEbWuzu0v5fdKOMe4Nb02T8ioVmsKbcjNojtoSElzZpLaTyFjblfpjQ4L9Ug0GmUnLlUYdYUxu+qEtb4Wu61KI5JHjsCL7D0wAy6JOZoTRZiKha9WllS7rIPO6Vbje/2Y1jJVU00FNOaaMaVCU3E1OJKErbSiylDzNxv93XAOc0sJaBQO353Wzs0Z5SCda87VnWJNbYp6oLNBjqrkRsSIy2JqTFc8QCl9nt0Nynb2gcZ5GhZvL9VCqE32NQVqC0yUN9msW2HMEA+nW2NBp1XqKpk6XEjIkQWi2ynt+gTe+gcgCRzt09cS81wWc55ccTTnIcKU4oWU8DdtQ3sCncjnzxjM/dGso151/K7TsPnbnBJPTT8IFo+UKtluW3V6jT6czFcdDSkk2d1G11AkePre2LSq1JqTm2DL+cWIs1TZQ6zHbuFtAABIFx0A632xfGc7LiU+n1Kjv1aU0uzj8dtRaYWQRr8QB0+7zxmeeqfPoGYBPQpKO7IshbG9ib21A3t5euJG90r6fofulzBuHj8AsAj4haG5LisVFlyFITCiBpSHIvdTocUo6tVhex53NzgDzQuNAmSqjT5LhL30TmlpxXaW35AbDe/ww1Ts0O1ZhlDayZem6y8oAC3tH8umGINShQpLzs5LkdxxwLeD9yhdlcxsfPmMaI8OWOOZBiJI5Wht6b30QqrNBgIMaG+8kPKCpBdCkgbb2H22wQUvNM+s1KFCakrRFbcIW8woJISBuSSMGdVybSKjD77BqrTLKka0w5EbWpagNrKUR57WtgMXQKXJS3H7dEF+SgrCk2Gknmjbkdj132xozwvGgo/Vc5+EliePF66HyROriDHhVlcNIckB50JDpWBpFgNgdrbHkcHPBOXNVxOs652jT7LpCA4QGgEbfR28N9974wR/LkVAbdZmvSG2tkFIvc331ahyOw2xpXydHZr3GCnqWlzsO6Sh2pAs4dGwuOdrfDBQwsDwWH4qPxsjgWP1/fVfYuFjz4YWOosq+fvleRlSqJl0BJUESX1m5ISAGxuogcsfP8ATXouVGHVlSFzFBIUsbpIIN0pF9rEi5/C2PpP5UEMTaTl9DiAppMtwrusgW0Daw5kmwx8rZvVT2ZL8VmG3GN9SVpAKgrqFEEi3p645OJPezGA7c+izSDxWotUnv5hqaGU9tJAKrhobpAv1PTlucFUDK81yXFh0On07vz4SwlAUVP3I3N9xfz+PTAHTKNOntPSmnkR448K3FOaQfS3M9NgMH0YMZOyRLqcZbiqvWX101mSv2m2EoSZC0G22rWhu/kV4ksQLhEx2g4/PCE0Fy/UMt5AfVGpEeHmKtouH6nLR2kVlzqGW+Tp6a1+HbZJG5rZvErOc4gqzPVmkDZLUaQqO2geQQ3pSPgMCiEKffQy02VrWsJSlPNSibAD44N05SpNOdW1Lky56mzYhgJZbuOYudRIvfcW2xqdTNVlmxAjALzS9pXELOs1K4Tsh/McUJ1ORKk13xvT1JKrqT70qB8sT/mPLuaKE+/QIK4MmMkyJ1K19qstjm4ytW60DbUlV1IG/iFyOWJhiltEJpmK00sLS00gW1AWBJNyo+qiTufPFXXan+jNcpMuhpZiVGGlMsvNIKUKUqxQmx2ICbhXQ6lDe2FaSaJOHxolcWjZV06BBpdJK34mqU8dAZW6U9mkEkAhNgehvf4bYs1KptEYi0sQ2CualBdIX2y+0IsNiLDfkRiPxCpMNNTFTpkhTEOoxmalEZVdXZocvdseQbWHEDmfDjzK9Femz6VMqMxTwTIQ/dRJShKTrIJPok/ZtfCHwjQSOO/nvxXwW6uFfN06I5VMxyXIAcdYmlRWtRW2yhJIQdPU2Hn5bbYq6NSZOc6i4h1yPEpsRtTz0g2bYjMg+JaxzCbkbDcqUANziBXK13RFOgxVIW2hBddXe4dcX4lK9dz9wxY5slfMOXqdl1kIZfnMtVeqaBYrW4m7DR/sobIVb9pwnoMPiicSZX87fvF+izBpc7Mdly1nGm5SeWzkenoQ4LpVWKg0l2U76ttquhlPkAFL81XxDf4jZ2kvh13NtdCxvcTnUge4BQH3Yrso0CTmrMMWjQlaXZaikuFJKW0gEqUbdABjTFcNaTlUszXmnq+W0kKLlkRw7qFgpv2rdLE79R0xc+JZG6nnUopHlrc52Q/GzdXKzTVSc209WZaMF9iuTMZKXG1HoiUgBSVehKh5jErNLrCcuCp0OS7Jy88pMRpgNgPRHtJPZPpAIKj9Ui6VC5G4IGjZNm0jNtKlUastQeyC9LVP7PsmdKSVJCQmw1aiTtbpe+MtpeZ6RE4iS4sKO5FyxVHfm91hYKVNtEgJdsonSttwBweRBHUjGaNzcS8tc3VvVE0iRgcDYP1UKZMZYFNjrVPkynLJUhS9ISTf6o5gXNrn7LY5p5hZbh1yYwt199DjERJUkFDKCsrPnv8AR8+mITlBkGvS4tZmBp+mvqZWyhGq60KIO9wAm4v8cdR6aZUZyO5Pjh1+pdqhCybO6Gh5HkO05YJrGMBa47DX9/CmHFPrlTlZtmxJUduOyFyrdopxSOSSon/dG3ptizMSLDpXz3nJyS6ubd2n06G+WnJaLg61KsezZ1XGq2pVjpGxUJMWA1W8zqjvdk3TWEKk1CShNnFR2kKW6EqJ2ulOkAbDUMAmYcxScz1aVVJ1m3n1eFtHsMtgWQ2gdEpSAkDyGF4SJjmiUNr79VrlfSKXeLGZXI4j0qSihwh7Eelo7HSPVzdxR9So4i03iDnJmR4c11gajul6St1Kr9ChZKT7rYsuF/CV3PlMlVJ2q9wiMPdigdgVKfVpudKr2FiQOR58saCzTMt8L8qR5rVKS7X3G9SZE1AedZVq2UByFgoW0Acud8ZsX2tBh5O4Ycz7AyjfXX4KCGTIZX6NAu/T7oUXVKNLq/dM5UxNEqq0pSagywWUq1WP07FrJSra7iACAd0qGKGeJtIzHU4M2NIguttoLnYnWCkkWKFDZQUCmyhsRuMH/E2TkuXkuRX1sxqpXX2URG5iO0S629bwqUkKsEgBdib3IA3xmJck5o4fqIeQmoZfeZYLyzYqgOqOhJPM9k9sPR23IDB4LLjYO+LS07a+W+n2sAnoilaGuygg3rooVQrkSoMSYXbyUCO6EpcWRbSNr6fP8BjWeH2X4rFGpM154vFmCjwLOsNpWpS7BIv7QWCT5Wxj1NoL1MccqtQdjLbKVhKCnWXvcPInGoDiG9TKfJhojrcdjhDDK0AIShIbQnYb3IOrnhrwA0xw7crVgZI4pc0vRFL9fpVYdZpsSK5Pltu9m2GUFDiBskKRb2gTYEdbfHA3mfP8DJspUKMY1dqabtPOueKFGV1ShN7vLHIqJ0A3ACueBanz5tAoFVzUl8iozHDSIJSoamSpOt90WGygjSkW5F0noMZy66F+A6rg7Ab4fh8I1up1VT9pyPFDRaTL4l5sqh1LzDUWWyBpajPGO2keQQ3pAGJVHzvnaqPmlonyq0ytJ7SDOb742tHW4XcgeoIPrhlfDwU2LGelS5ct9aE9oxGaCBHUoXsSdRNh6DcHBOmt0elvswqUzGhRzZTrjTZ+mtyC1+0rfffa/TGOftJjBUVuOu3FdV1IOx55GCWbwMsCzW52/SRooFKpWVq6lxNBpaIdXY1OyYClKeDyQDqUwpZudPMtquQBcEgHApUpxhocfjWQsFTTS7AeDrYDYdMWHEWo07L1TpRy8ymDUmFd9cmxgoJKyQWykk2NiFE2HpiNnxLtVYh1WAGWoFWjInsx7BKGHNRQ+2Lnkl1KrDoCnGho7xjZTseq4eLZ3b3QmraasKqgyk1AR23e2ddUpKA485pvci6RpP8ADrjXH0MTWQualehfhCTdrQCSb7cjy354xTJ8V2Zmmnpl9mUuSkA3FtASb6vgBfljaa5Ji0FqNNVCclJSkAt6/CoC25tzNunphOJAYQ0HddLsgAMfI7YUllh+VIqM6A3CdbiuM6lS5KwhDQTupSlXvpSBe/w8rjMniTDy3LkQcqMNukuFZqlQQFuKWdj2LShZtPPdWpR57csSc91ZimZbhUmEVhytI7/MVq3LIWQy2PJBUlS7eifLGRxocmrV+NBbIDsh9LKVG5Cbn2j6Abn3Y1YeAEWd6Q43FuzBrOqPX+IObpjxdfzRWVKvdIEtaAPclJAGLSn52zFVIzyKwg5kgNAKeanNFZbA6h5NloI89XwxRt02k015XaSZNVLavCdAaZXYW3sSoi++xF/TE5qsOuvspPdWWDrQGuyCWUpWNJuB0ttc3O3PAOnaP4m124P+PYrwnEVHmNCzqTV8bD18ijN5dKrVGfrVChxUsRW9L8V8AvxlnZOogeJsnYKFr8lWPMby83Gr1O7SphqPNcUpCUtEX0nkQm5scU9TzRT8qZ1ZMWnI7nHZEGqMNlYbloVcPgBRJsUkWP7SQoAbYGa63UMlZwqUCNLK2Y7xZ7c30utHxNqPqUEG/rhgweYEtNLijHlspbJqBYNc+a0xMmJGSzQ5MddbTHtZ1K9K2Ad7kk7keXljOa3GpXf3WUVWTFaKlLKJDIJQrVyukn/tiGjM0gzFuhau2YQXErUs6lFNtI39MdIq1LrDD0mVTSxIK/pHELNlkn4fdi44XQ+M2kz4ps0eoGh0B6fLX6omqOXJsyH2rEZRaQkFx6Me1Sr3JuFeRxovye5EVviHT4aX3HXEMSAkON6FpARvsefw+OMlg5/qUWXHUiUl1pskLBKQot3A0gkA9Nt8ad8n3Naq7xhjJd7u6lUSR2X0VltWT0V6i9/PbFRNkztBGiYZ4C0llhx8l9b2wse2wsdVZFgXys33W6bldpClBDk10r0q0mwQk7Hpj5azBOkVd17uzKkx0kA6lagFbC2rH098r8gUXLIceDLHfHi6R7SgEA2A63x80Vp5yo5fjPqUhThurS0kBKUevx2+GOdMA2cOry/fos8n8lGaocjuLRefjpTcpbQ26F3Vcath5dcE2dUSE5ZygFpdQ13ebs4LXX3teo26baPuwIQ6283S0NMMBTsdRVfs7hA2395N8GcNp/NGSJVJcjyVVWjOuVWOHAQX46wlMhCBzOjQhy3lrPTFNDw85/NLc00VHy5RolOiw6wvU/MeQp1k3s0x4ikHzUsEH0BtzxZHkBiHS6pQo1FgQVVZQd8S1hUZwhpa7XTcC2kWG4vckm3lObXClNLcgzUyg3/OJKC2tAvYK0n6pO1wfK4F8BNmJ1XncfHM55cR4QlDjoky2GQnV2jqUEA2JuoDbAPmCpvVSqPOOlJS2Sy0hIslDaSQlIH/AHJJJJN8GrqnG6VVXYzimXW4ilJcQbLT40g2PS4JBtvYmxGAalUabXarGpVOaL0uW4Gmgdhc9SeiQLknoAThuHGlrV2XGMhd1RdV2O3yfk5HYvSZApspXYoBKez749oKgN/2rY7y5UBCiud9jMsTI8Z6QgBekN3QUJ1Jta3j5b9MV2Z84w01hcOkrMmnU6O1TYDl7JdbaFi5bzWsrX7lYrKBNZfTWJUpaUoWyhiwF76nAbC/WyPuwEkLnyEuGg1XXfYtR5UCVIbMvtmXGkpUjU4r2lAG+kW5AeeL/ioUjiBWglNmgtoNq+r2fYt6Php04FXHlO1JLNwGkq8KVjkm3UWwaZjQnNNHpGZE60BpLVIq6i3csONjS08UjcpWyBbzU0oeWNTr2KU0HLRWrZJyVSuFUduqrcFWqcoNx3nQdLbKXLEhoDnuE3UeY6DBxVTT2qfL73oFNfSC+pQNiRa97beW+MuqufskSKRCoMetT3GITbaFSjCWXXw2AAlINgCSL72FgN9safCr1Ar1AbeitKqVKDelTimvDqTa6VJPJQ6i3UHrfHje0I5s/fSg7+l6fBbInElzNMoGnx5+SF8xyYVHyJUcx5ebpj0KOylyP2zKVBDqnEoCdHTTe9lXuQOgx8yy35U19+Q66t2S+tTi1qPiUtRJJ95Jxt3ygXQ3QqEzTZEhmDIdeLkZKglvwhCkBSQAbgKNgdhfz3xmuR6Ywurmr1RJ+ZqIkVCcro4EkdmyD+045pQB5FR5A47/AGTGBCHDdxv/AGkPZTgwf4V1nViQvihmB1HYMR25qlOrUd1KAGqyfreO+KmTUm2mKXFjo0CUXl9r7LgWV6dgOSTowOzsyOVORKmyytcqY65IfWk3JWpRUfcLn7hjuel1QprkJDzjzcZtCglJJFwXCfXZfPGx8WYuc/nRWxvjLqR3RIrZhZwcYLzkgUN0dqElKLdqxqAN/wBnV9+KjhzkVOfszfNDs1MRltlUh5xCdTikpsCltPIquRz5C535Ys8uZji0RNPk1NxTkCQ0qFOZb1EpjvJKF2H7SQdXvQMWHDyPTOHOfZUrNlUfhLpiVIjIisqdRODiSAsKT9QoKVj9rUNxY4wuklGEeY/5AEDnXjT9CaGtMjc+16rf8rUam5epiKHTdbMenKFkLUFrVq8V1KHMkk/ZyxBzBWMuOViHBrLURc9SbR2H0agFE8yq1k3sLX88C2XOMWUl5gnvyKo82xOWgMIMRaUxgnwjtFdCrncXG25GDmdBpTssSzS0vSlHxLU2lelIubnV0N+nPa3LHynGYSfDYkyYwOtwux1I11+/ovS4eVk8OVtaGqq9L6eY2WLfKAq02nOU+gtxYMKNLYEyQ3GSNbhDiggKWRcgWvtsTc9BgByUhZpGctbaXWvmQjsz9ZfemNH+LHPFBUtWeq2h2Q9IRHlLZaUtRIQ2D4UpHRIGwA/PDhmqybkdpl4gVDMjrcnsyPE1BZJLZI6do6Sof2WgeShj632ZhfZ8KyNmtD6lebmcXzuco8KHNTGbRLmNxO0dQlLaRdadRtYBO3247zNmJ+p1mSwla3LqWn6QWAOo2PoAMVNLrqplUjtqZUW+2Dq3NyogWNz6CxwzKfLURbyQtYeACFLFibje33YNkbmm3jUpMhdsiWuuhvIOWAypSmu91LWQNi5di9v9nTgr4W8NKZWKdHzTOfU8oOqMeKjZCVIVYF5XM7i+kWFrXO9sDOXQvMWVJ+WXUn5wir+d6a1zU8Ut6ZDSR1JbSlYHUtEdcG3DnOOV8sZLXFXVpciXKWX3WzEUWoyiNOkftCwBJF77bbYydsPnGFJw38zQ09f9rZ2d3Xfh0wto/fmjl+WlFNNSATIbLetw3sTzvY9TflgQpNKpGYZTr0NxZll2ym1J0A35beXra/PFtRM15ZrtC+aYct6bJa8K2XWS0VI1jxgdU7jrcdQMQMwx4DcCryKQtcFcWE4GlNpAWpaQSVIWdwRuCfK9jfHi8LhpIpjBIC1zjQPFXz1X0mPHNlwAxLW5qsmqNU346EHnp8Vj2b6q9Uq9JQ9o7KK4uNHSjZLbaVqsB59SSdyScW9XUkcPMphaHXHi7UinQLnsu1btb016/vwNQafNn1FiBDYcly5LyWWW0bqcWo2A+3F7nOuxY835ppUlL8ShxEUxmQ2m6XVhSlPOpPUKdWsj0CTj6NlplNC+VFznuc925XkGU8mOJS4TqHo7DqgtawXhqGnryHivbEio5td7gae9NkzYqm9AbWLKsANzb3GxGBeFNdmKlyG9brqG0NJSASCnUCR8dOO3mG0TBHedcaWpJWu/O1gbD93wxnMLRQf8UwSPY0tboCiHiDJUxVaa20hwRRRKb2Sb7hHdUH7dRV8b40KFwiby9kZGbhME2oSIqHR2V+yjtuADw9VK0qsSdhc7dcZ9MbbzNkunVKPrU/l1Ip05tVivuyllcZ42+qCtbR8rI/axrTXEbI1NyDHyo3V5k0Ij9kX3YbiQPFqO3TckJHoLnGx4aQQdLTsJP3E4l5bqL6rMnAEKKTsQdxblh2nNrW444pkvsssOvKBuBZCCqx9LgXx3K7CUDLgupfiqWUhQBC0HmErB5G2/UHexNjiLVm5gynNXHU80HH2Wl9mrT2qDruk+abpBt5gc7Y4sMf8A6ZHaar7F2rjwezvbGZXAM0I3zGhYOwo7830pB1UnP1eW9OlLCn393NKQkcrWCRsAAAAOgGC/Py1KzDDRIPaqbpdMS6jXpLajEa1XHna2B7KNB+f641ElqManspVJqEkjaPFb3cWfW2wHVSkjrhnMOaXMzZnqFT0d274+pxKQkXYRyQjb9lASPhjtlpLdF8SBdRcV6xBjspllSmS68ytLQbVdagepHT34YVVBTYyWexc7VKU37UXNzsbdLfdjyW+YynXShRcS0G0678tt/wB+HqS253VTjjqVJsbtE3O/8LXOFSu8Nv1CJz8wF8KmlyGFNkBKg4o+PoD5C3L7Ma78lJos8XICi62S5DkgpA8QsjrjOHnoU2G4hiKygN2QAoaVqO9iDb/q+NO+SxTHI/FuG+72iR3aSlCVJtv2dyOfTDY5QdDoiYdaX2xhYWFjUtK+dflks9vl7LqfALSnzqUeX0Y5b4+ToAMiQ1DW54lKKEKUToRfmdt/P7sfU/y2HVIy9lgJNgqW/f8A4acfM2WGUxKi1JqDbjTST4ApICVnmQb9LeWM85ytc76JThrZRVV0u5ZocSHS1dnrKlLU6klTp8026E/G2OHZTmWH4teizZLVUQElp1tdw0qw8SR6+RuLXvzxT5vrcqrVVKGUHSkBOlu5AI8iRsPdivqk6TPgNJTHcCkp0re0klw9Qfj5dNscvD4aSmOdudT11QcovMbLmcnBPgyIWXa05u5TJjnYw319Vx3Ts3fn2a7AE+FVtgyck57oUoTI+XayHQCEvRoqn21Ai1gpAUhQPxGM9MWUtI/k76rCw+jUbD7Mafws4Q54z1Alu5Zkrp6I5CXX35TkZvWRcISEglRtYk2sLjHVMYBs7qnQgrl3L3EKqxAK+p+j04G65FacTCbPv1ALct0ASo+QxFfr9Ly7T5NJyw87LfloLM6tOtFsuNH2mo6Duhs8lKV4l8rJFwR6u5PzNRK/Np9agVBVSirKHFKQt256ELF9QINwb7g47iGtNRQymmTe0FklRjKJUPinYYCQEaMCEsDf4hUTjiYjzjkYlBX4QCLEedvLBdlSM4KJLdiJDjjslGpwpNk6EFV9+e68DMqi1V14lulT9J/0Zf4Yv6W1UqTRmmRSKip5ztV/5O4QAohNrW/sYuZjjH4d1JGEs81XKjuyam4lhxvWTcu2NkH1P/XPBRRM0RcpNllKDVe+s9nMiPoPYyWyb6FAG4I2IUN0ncYFYNPrsaa2W6RUlDXq0IjueI+XLHVVp2YXJJd+bKo2q/1mFk3+CdsBJC57gL0CU2JwcAi5vJsKuu96ynOaeU6NXzRPeQzNY80p1EIfHkpBCvNIOHIVO4pZVbkxKPTM1wUy1fTNMQnbOEC3MJPTa4OAqlUOrqWtMqm1LsuZHdVkk8gLkY0qk8CeJ9Zyia7R3no0EoU41CcnONvyEC/iS3yF7bBRBPxGL7oF9H/CaGeKlV1qiZmqzrU7iLXfmZppsJbFRWFSSkDk1ER4yfUhIJ5qwMZoze3Ohs0CjQ3IOX4yy6EOqBfmO2t2z6hsVWuEpHhQDYXuSa5GXaqylb6qZPccUb7xnL/bbnjxdJqrrakKpFQA5j+SL3P2YNoA0aNFfOgtVsR5UUqcZSLqGwJ3+ODrNrkhik9k2r+jbbVpJF7ACw+I5dcCEPLtYMhtK6TUghSwDaK5yv7sFNcgVWtSGYkSnTUBaiXFmM4Qgc7k6emM+LZb2HgGz8kRbqqTKa0fOKY7sYHswpbzhJJ0pB8IF+ptgpazVR8xNR6DmBMsIjjRT6sw1rchgn+acQP51m5uADqRc6bg6cU7dEfpAUWqdVZMlF7qVGcSg28gAb3xAqAzHLf1oplTQnbwIjOAW8uW2Aaxz5S9o0rlQWeEVu8O6+iKp2kRG8xRSSe9UZfeUn3oT9Ig+ikg4saTL4zNNohU5jNbMZpru6EuRVNttotb2nEgAgfWJuLDfbAhSck5kzBVoUSmw5zc2S6lttPYLaIUf7ZAAA872wV8QeCnEDJbEN/Mct6qw31dmhyG87KDa7E6VpULjYc7WNueGdxG4EvF/K1GWBYJCr1M0nK61TMxT42Y6vr8FKiv9uz2h6ypA2IvzbbKirkVJwJ5srL9ckvVCqrMmoyF6luEaAgAABKUjYJAAASNgAAOWH4tOqlJBbFGnPOFWvUmK5YX6csR6pS6rMbRppNRWu+5MVwW+FsE0OzihooAb0Cbyp2zdWSo+FCWnFHew9g2/fizrTLq2u8pDbTLQugpP84R6dcQaTTKxEdcdNFqBUGtCdUZwjcgHp5XxcSok7sSl2lVFYcSq38kWelhtb34VOx/etcAkStdmFBQYLMth6HPizno8mGUvJdQ4QttQNwpJHIgjBY9KoudkqLEiDl6uPEF9D/0cGcs81tLGzCyeaFeC52UnlgWap9bixgp6k1EB1OlITGWbADyt1xVCl17vAWik1GxIG8Zzly8sEyN7rDtQjja7Yo1cyTnXLslmdEoVX7dsEtSYjBfb3Ftlt6kqBF+pBxYOQOJ1Ypxbrrs2m0wG636wtMFm3kpS9KlDf2QFegxB4e8Ic/Z3my0Zd7akpjJSX5Mh12K0Sq9kiwuomx5DbrbbA9mzJGbsv12XTq3T6g7UIiwFu6XJCVgi4UldiCCLH88MEDaBIThmDaBNHhXcuuUvKsORCyw93+qSWizJrRQW0NNqFltxUK8QuLhTqgFEXCQkEk54XkocHZlYSPEUm3P0wRMsVVASlNHqAPLUqIs/wD+cVsugVRUg9lSKipN73MRwX+FsFGDdOCoDilcZXWXIspSWi24op+kvyslRv68xhygR+3rErvDgdS0jSdQJK7+vT1GGqbCqkKmOFdOqmtThIb7s5vsAPq+/E+hUurRWXZUqHMZEm6VI7s5q2+G2MOIY4ZyOaAS6Nq0j1c5QfXVYy4g7TUw4ypjU3IaOymnE/WQRsR8RYgWeTRaLm5AlZZkMRJJJvRKi+Gnkr/+y6uyHk+QJSvoQeZFa3CrapBSIVQcKSSkiEsXB6HbFWKZmBOo/NVSWlV7BcZwi562thuHw7hH4tUQbY1CNIeXc/ZZqYXDy1mGM+qySpEBa0rsbix0lJt0I+BxbVSkZvqkZDucaimiQGgdKqursCkdS3HSO0cVv0Rv5jDHDzglxPzhRZNQospymQ2lFCESZbsbtljmlCQOQva5sL7X2OAtWXq3TZc9iqUmpd+YcW07qaWpQUCQoE2N9xzub40PiAFhGS4NrMa6KbXc4U7uass5eadbpLy0mZMkgJfqLg9lSwLhtpJ3S2Cd/Eok2tHp1FZo8hL8iS06Fo0p8JAKuf8ADFE5RasXu0TS553uNUZZ/hgiYaqz7CkOwJZWVBSAYzgIIHqmwwvFMflAZtyheCBopmYXg8wH41kvaElax9YAkH4fhiqhvNSCt96O0t1NgUkbqPK+3PbDkRmo9zfakwqiHyb7x1kK+7FZEiVODK7ZyBN5EAd3Vc+u4wmOBwYWdPVLLSVcToSgluXFgqNinU3cWAA2KU8xb0xo/wAmSsrm8YYcchSQmLJNj/7PLocZauoqDSw6t1hfJKCm23kq/XB78lRSl8a4a1blUWUb+f0eG4WI34+EUYt2q+58LHmFjoLUvnf5YrcRVGyy5LV4W5T6koPJZCE7HHyRNmPSHu2ClAJVdspB2N77Y+6flHcMZfEnI6EUtsu1Olv97YZBsX06SlaB6kbjzKbdcfFiI6E1Lu8gqQzCB1sFsg6k7FOk73v54Q/wuzbpL9HWUaR82ZwpdPZmTM715T7g/mlTF6U6gLXF+fPDNV4r5jiMrjQ83V9bqt+27+s+L+AHlgZrlSLokLBWULCUJ1KPhNt9vPFZR7sIcfUzqKhZK9jt9YC/XGSKN5HeSE302/aQ5uVbfrd4iJ5Z2zD7+/Ofjg94a/KpzZktmXHrbb2aWXzraVMlqS6wq1tlkKuk7bW57+eMalLCnlAAWvtbyx7BjmTJS0LjV1AvjpXpaZm0srTJ/G/iZmaq1GrsZiqdPZWvUmNFkFqOwOQSkHyFvUnfFarjDxMdeQ1GzpmBTjhsEd8JN8UIUI8EIW4tal6klCjbSB1A88P5dMeJDelLTdxepCdtyLj+PljPncAXfRKEhJtX/wCs/isy42mVnHMDSV3I/lR3/wC+OKvxf4lQHWmxnavD6JBVeUb6iNX8RgRqlTfmBslai4i4KSmxG+1/3Y7r2h+ouhf9G4G9CPaIACf4YY3Pu5X3hu+EbSOMPEGFDbcRnitOaxfWqXq287fb9mKo8auJjxWpnOdfUlG5IkmwGBWoualaSPYAShPMAeWIbTxaZcRb2yNxz2xGNIF8qoyazI4hcY+Jkt0J/TquITfxKMo7Y0ujfKyzXScrJobtLZqtVQgts1d94g2N7Lcbt4lDzuL2F/XAmFKahqVpuFH7RjuGUrl3WSkAXNsQ5rJUL3WT0RjL4z8RmVJDeea+u/tXknn6YTXF/igplT686V9DY2ClSSLnAhJV49Qbt4wUg38V8SJsl9UdlLxJZ3KUdUg+eL1oBV3rqCNIPFXiO/FVJdz/AFxAAUtKe8GykpG5xHpfGLiROqLbC875g0G5UUyDyG9/QYEIzzrrTjKQkJS2pIv+ydvs3w3GBhtuubguIskjngHZqIvXhEJDytFXxgz6lbq2s6154nZttMgnrucULnG3iWHCBnSvpudgZJwK0+S82+2kXN7pAHmeuPJzSkvBbjmtRvtzIwEYLHZXG1A4g0VouXeNfEim1KJUHM3VGodg6lxUOU+VsupvuhY6gjy5c8F2ePlQZrzk0zFo7DuVmYq9b7sSUVuvKsRbVpFkb3tbfbfbGExivWFpUUf2jvb1xaNOplNEErWdNgb2v5/HFuL7ItC6VzUQy+NPEhD5Dedq+U8wBJPLDCONPE5wEpzrXrDr3o4GZjij2RuUpSmwR5DEUOhN0JudfXyw1t0ibI4hHrPF/iStpSk52zApQIB/lJPvx1F4vcR3HF6s8153SoJCESiCrAhHWY8HsgdBJOsgcwB+eIlOecbdW5cEAjc8+eEuL9aQ5zRNrQKvxj4jN6UR85V7Wj+cCZBJHvtipRxr4mrXpTnWvX/1k4pIzynFPFaijUSqw2+3FYhJQ7ZJICuROJC5wGU8K2yGqW0cPvlM5zyW/JFbcezZGkJSQiXJKHGFi+6F2OxvuCOg5dabNPH3P9eqsyqxsx1GkNukdlCgvkMspAsAPM+Z6knljNErCbBfi0n1scTSCUBVghKhYgbXHpi7dpaF0rhurwcbuJZ5Z3rxPl3k4lM8XeKDpTqztXkBfs3lG5wEsJAkKsna+xvvhx2UsvElR3Gx6pGGuzbBG6R2wRzI4v8AEWIkJOe64tegq1CUbczbpjuDxf4iLYEiTnqvjf2UyTsLbE+mAJ9PbFKiTqS2m9xa+18Nqd1FIWo3vfTfYemFEOIq1LO1o9m8aOIXZhyPnavHoNMk/fjiBxc4lzQVrz3Xm20m2rvCiVegwBKdJSUJslKjcm2LCCQ02hoL58yBYX574unBtAqi8tatwyH8qLNeVYUilVmJ+kylLUuPNkyih1u49lex1C+45HnuegnVuL/EWQqVUP0zqrC3XVK7Jl8ttNXJOlKegHIe7GermjtkJUS4STdSRbEuQ4Qwh0kaTZIbULk26jAEPNWUBldVK3c4zcT21WcznmFBPIKkKF8c/rs4kIJvnev7f6UrfA3JkrcUtC9StjbV5HniqAK7De3TGgWd01ry7dHX65+IyhqOeswJBPLvasWjPE/Pjzd1Z/zI2oXJbM1V7dN8AbadDKC5cJT7HUX89sdPlLZDjRUpKvDYnc3wh5c7QGksvJOi9zDPq1aqT9SqU2XU33tPaS31KWtdgALqPkAB8Map8k5oni7AdKgLRJQA8/BjMmkLKEoDyWwBuk7D7cfR3ySuFdUp9Sk51q8ZcaP2Co1PSsEF7URqdAP1bCwPW58sFG8u0RscXFfUW+Fj3Cw9aF5ijq2RMrV6SZVUy7SpshQsXnoqFLUPVVrnCwsQi1FUng1w6Isck5fI5/5Ej8Me/qc4d6Qn9CqBpHIdyRYfdhYWIqoLn9S3Df8AzHy9/ckfhjpvg5w7ZN28lUBB80w0D+GFhYiuklcHOHaraslUA2Ft4aOX2Y6HCDh8lsNjJtCCBySIaLD7sLCxFVBcDgzw6BuMkZfuf9CR+GOlcHeHi1lxWS6ApSjqKjDRcnz5YWFiKUFyeDHDkm5yRl8//pI/DHJ4LcNz/wDQ+Xv7kj8MLCxFa9/Uzw5CdP6EZf0+Xckfhj1PBnhykkjJGXxfY2hI/DCwsRVSR4NcOlEE5JoBI5fyJH4Y9Xwb4due3kqgK98JH4YWFiKUF4ODXDoAgZJy+ARY/wAiRy+zHp4OcO1J0nJVAKfLuaPwwsLEUoLxHBrh0g3TknL6T6QkfhhK4M8OVG6skZfJ/wBSR+GFhYlKUEk8GeHKQQnJGXwDz/kSPwx6ODnDtKNCclUAJvewhI/DCwsRSgvDwZ4cq55Iy+ffCR+GPBwX4cDf9B8vf3JH4YWFiK6XX6m+HdrfoTQLf6kj8MeDgzw5TyyRl8e6Ej8MLCxFVBeng3w7KtRyVQCfPuaPwx4eDPDk88kZf/uSPwwsLEpSgl+pnhza36EZft5dyR+GPf1OcO7W/QqgW/1JH4YWFiKUFyODHDkG4yRl4H/UkfhhfqY4cXv+hGX7+fckfhhYWIrpeng1w6USVZJy+SRbeEj8MefqX4cf5j5e/uSPwwsLEUS/Uvw4/wAx8vf3JH4Y9HBnhyLWyTl/bl/IkbfdhYWIpSR4M8Ojuck5f/uSPwx0vg9w8WAFZLoBA5XhI2+7CwsRVQXJ4NcOibnJNAJ8zCR+GPP1L8OP8x8vf3JH4YWFiK6XX6muHWnT+hOX7eXckfhjn9THDj/MjL+3+hI/DCwsRVQUiFwoyFT5DciLk6gtPNm6FphN3SfMXGCsAJFgAAMLCxFdL22FhYWIov/Z",
  "comparativo": "data:image/jpeg;base64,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",
  "hotspots": "data:image/jpeg;base64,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",
  "validacion": "data:image/jpeg;base64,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"
};

// Serie anual Landsat por UOF
var STORED_SERIES = {

  "I": [
    [19132.53,62747.24,25707.75,null,null,null],
    [50617.48,33659.64,23310.4,73123.31,135.99,25093.77],
    [56939.19,27624.41,23023.93,60442.1,870.6,3768.5],
    [38520.96,26175.21,42891.35,43339.29,4283.78,984.94],
    [27201.34,28768.61,51617.57,20703.97,1443.86,752.04],
    [26908.2,18883.85,61795.47,17873.3,649.18,1904.21],
    [23334.76,18308.79,65943.98,23659.91,1723.42,382.9],
    [20062.24,24196.22,63329.06,17317.42,1079.39,701.43],
    [36177.48,19955.08,51454.96,14650.62,212.72,2823.08],
    [32286.27,20207.35,55093.9,21018.98,1857.79,803.27],
    [35903.86,19764.2,51919.47,18831.72,735.22,1227.61],
    [32285.95,19938.9,55362.68,24364.18,1095.15,1502.76],
    [35838.49,23464.54,48284.49,36117.7,1752.87,2037.55],
    [63806.78,29840.55,13940.19,54107.93,2816.46,3724.04],
    [76897.92,29847.51,842.1,93531.36,2311.46,5017.15],
    [80117.98,27446.04,23.51,97748.14,1432.53,6595.53],
    [81555.23,16585.1,9447.2,97618.39,712.79,7794.06],
    [87561.71,18699.13,1326.68,89600.58,4989.66,1719.91],
    [71395.1,26762.23,9430.2,94602.28,8638.37,765.92],
    [69473.34,34142.25,3971.94,93778.84,2557.88,2905.12],
    [79115.7,26228.7,2243.12,101125.29,816.93,9443.77],
    [87037.27,17976.29,2573.96,97516.02,912.35,6974.69],
    [80758.43,18810.0,8019.09,96670.84,2450.83,3596.51],
    [88187.51,16024.83,3375.18,95362.33,2159.52,3175.02],
    [80418.64,21090.96,6077.93,93511.81,4735.34,709.62],
    [74353.8,24310.51,8923.21,null,null,null]
  ],
  "II": [
    [29571.18,1015.33,40671.3,null,null,null],
    [40991.81,755.25,29510.75,22783.14,30.36,380.32],
    [30208.49,680.23,40369.09,13770.86,31.84,118.55],
    [18024.99,594.51,52638.31,7388.34,18.63,76.46],
    [16233.64,949.99,54074.17,1808.01,12.58,21.62],
    [12188.71,1064.88,58004.22,1197.22,21.94,17.47],
    [15798.56,1175.05,54284.2,2332.71,95.91,60.95],
    [15737.12,4446.42,51074.27,1412.63,19.62,32.18],
    [7929.93,619.47,62708.41,2716.48,2.2,429.64],
    [16793.4,433.98,54030.43,1672.4,7.04,27.62],
    [13269.22,475.21,57513.38,1946.54,5.68,42.2],
    [11744.41,421.0,59092.4,2040.66,14.71,19.41],
    [20857.36,1080.13,49320.32,4612.95,24.17,54.54],
    [35688.35,1134.99,34434.47,11110.89,15.77,499.85],
    [40623.84,1234.07,29399.91,28623.47,102.63,497.87],
    [55065.36,1239.48,14952.97,25889.74,42.27,393.5],
    [34575.1,715.23,35967.47,22301.03,24.05,538.71],
    [34159.13,431.81,36666.88,19080.27,45.67,267.72],
    [33899.09,892.46,36466.26,20972.67,128.99,56.63],
    [39086.39,1751.99,30419.42,21371.99,72.79,198.48],
    [55602.0,709.22,14946.59,28610.93,27.78,1127.35],
    [56111.02,1155.98,13990.81,29622.39,103.69,178.43],
    [37236.84,2036.11,31984.85,31069.58,79.46,242.78],
    [60898.91,725.43,9633.48,27821.96,40.81,1212.58],
    [41866.26,697.31,28694.25,30189.37,49.13,163.34],
    [44402.71,1575.71,25279.39,null,null,null]
  ],
  "III": [
    [6582.15,4082.79,53443.3,null,null,null],
    [15694.06,628.94,47785.24,2229.13,10.09,435.31],
    [11208.16,6512.33,46387.76,2314.55,251.44,19.49],
    [7154.22,963.46,55990.55,1234.17,17.14,236.92],
    [3691.25,780.08,59636.92,927.7,11.89,129.64],
    [15108.22,1954.82,47045.21,371.81,25.76,13.57],
    [2235.38,436.19,61436.67,72.73,4.94,1.53],
    [8346.82,1373.78,54387.64,127.67,0.18,4.77],
    [4309.93,339.32,59458.99,292.86,2.97,52.41],
    [9827.85,1597.48,52682.91,764.11,35.83,21.02],
    [13353.96,991.1,49763.18,68.52,0.67,2.61],
    [3345.76,479.65,60282.84,204.32,4.95,12.86],
    [13356.06,1456.28,49295.91,574.46,3.96,36.83],
    [10041.71,479.23,53587.3,2841.55,24.32,162.76],
    [28556.51,1547.32,34004.41,7135.38,47.72,172.1],
    [45258.23,699.67,18150.34,10051.52,10.13,595.24],
    [15638.4,325.98,48143.86,12139.32,13.69,140.22],
    [30849.55,469.87,32788.82,9581.42,37.29,91.09],
    [30413.1,1542.72,32152.43,16708.36,245.33,81.99],
    [30511.42,2495.73,31101.1,18587.24,76.03,487.49],
    [36579.52,732.04,26796.68,21880.73,22.2,1551.44],
    [33224.56,539.25,30344.43,21979.57,66.73,210.56],
    [30578.45,4272.85,29256.94,25792.88,74.97,203.02],
    [46478.53,1354.93,16274.78,25110.57,51.14,1844.36],
    [29373.43,2709.83,32024.98,24770.9,380.28,219.39],
    [34018.24,1282.81,28807.19,null,null,null]
  ],
  "IV": [
    [21874.06,33624.78,12770.71,null,null,null],
    [28394.28,38294.52,1580.75,54012.06,4812.63,889.05],
    [14629.94,45938.62,7701.0,51843.35,5547.58,455.7],
    [14243.34,40657.74,13368.47,43114.1,1644.93,2418.29],
    [16421.21,34436.15,17412.19,40168.14,2030.82,1665.6],
    [11901.68,40088.12,16279.75,26120.87,2010.39,457.03],
    [10058.91,20008.37,38202.27,26002.56,618.15,1341.1],
    [14550.36,31482.2,22236.99,22195.64,1633.1,785.03],
    [17319.96,30758.53,20191.06,24894.77,877.53,1451.46],
    [15574.79,31333.01,21361.76,30033.03,1219.31,823.36],
    [24043.87,26649.94,17575.74,23428.08,729.67,2226.86],
    [14471.94,23384.76,30412.86,26591.39,2973.37,599.79],
    [16679.42,31299.93,20290.2,29125.22,2286.33,1102.3],
    [25645.58,33262.39,9361.59,45518.51,1348.2,4401.94],
    [36541.66,30314.79,1413.1,58785.29,1550.83,1865.68],
    [34486.36,33766.21,16.98,61959.87,3160.76,1419.3],
    [34501.72,28179.96,5587.87,61980.23,1371.57,5217.18],
    [40673.18,25502.8,2093.57,61348.0,3438.77,1449.6],
    [29638.97,36683.72,1946.86,63595.11,4537.67,272.5],
    [38465.72,28230.0,1573.83,64833.69,1134.25,5219.73],
    [37376.46,30580.18,312.92,65752.09,1491.5,2736.59],
    [46908.17,20606.98,754.41,64483.94,1692.72,5235.31],
    [37268.64,27880.43,3120.48,64130.37,5341.61,403.57],
    [40792.78,26080.65,1396.12,64152.03,2830.7,1167.63],
    [33456.1,33671.22,1142.23,62433.95,5235.07,573.44],
    [33275.28,30168.47,4825.8,null,null,null]
  ],
  "V": [
    [24766.59,4349.82,94040.58,null,null,null],
    [50981.29,5838.71,66337.0,17757.84,93.47,509.84],
    [43200.71,3829.58,76126.71,27380.43,223.93,584.86],
    [36650.64,10235.75,76270.6,11272.58,398.43,111.75],
    [12117.42,2601.89,108437.68,3303.13,31.07,213.52],
    [11497.51,1530.28,110129.2,2989.67,70.12,57.69],
    [23055.66,4050.61,96050.72,4277.27,112.63,282.4],
    [35446.23,4528.26,83182.51,8548.73,19.45,700.11],
    [20137.34,1815.57,101204.08,10639.5,83.11,527.09],
    [39525.94,6317.07,77313.99,8881.77,293.99,62.91],
    [48025.72,5997.8,69133.48,8906.3,120.48,365.24],
    [21560.51,3517.77,98078.71,13207.95,342.49,835.48],
    [45411.37,4102.98,73642.64,2968.23,23.06,78.48],
    [19765.5,2316.08,101075.42,7203.3,42.75,223.88],
    [67740.7,3557.25,51859.05,17905.96,104.58,816.19],
    [78408.15,5310.59,39438.25,52103.83,571.34,418.15],
    [65540.8,4493.72,53122.47,45398.03,105.05,898.58],
    [51133.93,2914.7,69108.37,35689.76,131.01,592.66],
    [42724.32,3586.72,76845.95,36621.42,506.1,142.3],
    [65763.3,5303.3,52090.39,23076.08,298.25,208.04],
    [40235.72,3847.31,79073.97,20038.65,58.08,356.08],
    [36629.64,2716.18,83811.17,13145.9,24.68,783.35],
    [51518.0,3716.56,67922.43,23110.8,153.96,194.47],
    [69892.05,4509.49,48755.46,46301.59,500.37,443.77],
    [79977.05,6146.35,37033.6,38758.79,164.45,349.14],
    [42043.86,2756.14,78357.0,null,null,null]
  ],
  "VI": [
    [26212.11,3373.44,55751.41,null,null,null],
    [13960.28,2682.21,68694.47,6870.16,367.33,131.01],
    [19706.88,3267.8,62362.28,5264.82,29.06,436.84],
    [17692.28,1422.21,66222.47,5573.8,13.0,905.16],
    [14788.65,1239.34,69308.96,7160.62,65.93,107.69],
    [15397.77,2278.46,67660.73,4525.75,73.42,29.97],
    [5316.71,514.22,79506.04,2896.85,12.79,252.59],
    [13661.89,1855.91,69819.16,2765.18,25.04,29.91],
    [8603.26,629.34,76104.36,3840.2,40.84,99.0],
    [24018.72,4784.29,56533.95,7060.67,263.56,65.61],
    [49327.27,1600.72,34408.97,5450.93,12.16,973.07],
    [9248.51,1288.11,74800.34,4513.77,51.65,97.83],
    [14648.85,1048.15,69639.96,3808.52,28.99,220.45],
    [19047.37,1415.43,64874.17,8962.8,149.51,139.77],
    [29947.26,2783.96,52605.75,15124.87,279.72,238.86],
    [43368.64,2211.11,39757.22,16313.86,107.22,586.91],
    [20750.04,1287.44,63299.49,9719.26,181.75,157.53],
    [18126.56,3031.76,64178.64,7340.6,42.03,70.11],
    [23564.81,898.47,60873.69,4370.68,3.68,1484.39],
    [9258.67,613.59,75464.7,8081.0,78.19,46.11],
    [34591.04,2129.43,48616.5,8882.25,36.36,205.94],
    [37322.59,874.8,47139.57,21630.24,27.73,896.49],
    [51201.58,5059.24,29076.15,25328.61,400.47,147.38],
    [65146.96,6749.18,13440.83,13640.87,177.61,572.25],
    [17253.78,1429.62,66653.56,11554.18,24.82,1189.53],
    [27148.31,681.57,57507.08,null,null,null]
  ],
  "VII": [
    [30436.48,10161.46,135543.15,null,null,null],
    [59349.49,9791.38,107000.22,16063.18,192.51,1875.57],
    [52705.96,14439.98,108995.15,25058.69,649.06,776.56],
    [43390.48,11901.57,120849.04,18139.13,563.85,1240.47],
    [28652.81,8914.05,138574.22,12975.89,364.7,543.22],
    [43909.93,8840.99,123390.17,8256.76,45.22,981.0],
    [40464.41,6536.23,129140.45,15024.63,221.39,922.53],
    [33901.08,6237.42,136002.59,8684.51,242.36,268.1],
    [20370.15,6366.95,149403.99,7877.95,186.29,480.2],
    [57999.71,4681.03,113460.35,7010.6,105.21,595.44],
    [55439.97,9868.35,110832.76,14513.0,250.98,257.91],
    [45992.14,4865.31,125283.64,19995.92,245.67,1579.51],
    [78294.51,9794.4,88052.17,26341.32,408.79,482.29],
    [55972.18,5374.1,114794.81,36742.78,86.16,2573.84],
    [100214.14,4937.1,70989.85,49643.45,406.65,741.99],
    [119422.04,18030.26,38688.79,70043.22,1483.76,331.61],
    [83345.08,5641.34,87154.67,58951.58,55.73,8995.75],
    [65226.57,3278.57,107635.95,42177.55,236.11,1407.79],
    [58519.73,4774.88,112846.48,42332.83,903.2,340.03],
    [103786.33,8680.76,63673.99,27494.06,841.75,484.96],
    [55030.75,6203.48,114906.86,26303.56,203.0,1127.66],
    [51426.15,4071.69,120643.25,26303.52,124.49,1537.21],
    [87997.46,5043.81,83099.81,48099.29,412.21,1207.66],
    [117995.11,6214.74,51931.23,72426.48,657.63,1198.1],
    [102738.1,5457.19,67945.8,63569.17,160.21,1632.72],
    [80343.71,3155.05,92642.32,null,null,null]
  ],
  "VIII": [
    [28910.72,388.48,98820.66,null,null,null],
    [67600.23,1277.57,59242.06,17955.35,33.83,113.53],
    [41077.67,1290.74,85751.46,9531.98,42.46,94.62],
    [19067.18,951.18,108101.5,5123.87,9.25,132.59],
    [36131.5,562.59,91425.77,2204.09,1.26,75.77],
    [27905.11,666.35,99548.4,963.28,1.09,42.66],
    [9120.3,262.19,118737.38,2126.33,8.8,32.79],
    [20497.45,329.05,107293.37,1525.22,2.07,25.96],
    [19991.79,534.31,107593.77,2152.06,0.18,83.67],
    [44499.72,459.45,83160.69,6290.88,22.88,119.75],
    [60611.57,8630.46,58877.82,17747.9,45.78,73.79],
    [47541.21,750.23,79828.43,22919.5,11.88,2471.59],
    [61248.5,624.55,66246.81,15622.59,5.58,124.88],
    [35323.02,352.88,92443.96,21248.44,5.2,137.17],
    [76476.94,362.96,51279.96,12908.09,6.66,46.82],
    [37715.86,354.27,90049.72,21287.06,32.51,45.88],
    [52435.38,531.25,75153.23,17653.51,14.74,71.69],
    [49137.09,1064.91,77917.87,22312.8,21.42,128.56],
    [56122.49,805.79,71191.58,22022.63,12.02,280.92],
    [64163.97,1064.64,62891.25,12462.24,35.61,57.91],
    [29033.88,1645.43,97440.56,5440.79,10.13,78.97],
    [22033.46,524.9,105561.5,5063.58,5.67,214.41],
    [49886.12,1061.44,77172.29,6782.43,10.88,139.58],
    [67198.09,582.77,60339.0,23656.12,44.61,366.72],
    [79457.12,788.82,47873.93,46594.79,35.33,194.38],
    [78492.06,452.07,49175.74,null,null,null]
  ]
};

// Matrices de confusión y puntos de validación
var AUDIT_VIEWS = {"VI":[-74.63153,3.92903,10],"V":[-75.3246,4.36251,10],"I":[-74.87638,5.09739,10],"IV":[-74.93137,4.67035,10],"II":[-75.15534,4.98827,10],"III":[-75.20406,4.67297,10],"VII":[-75.53289,3.88516,10],"VIII":[-75.79956,3.31173,10]};
var AUDIT_LOW = {"cerca":2229,"erroresCerca":848,"resto":4357,"erroresResto":383,"casos":10};
var AUDIT_CASES = {
  "VI_2020": {"kappa":0.367220903,"bosque":35,"n":370,"omitidos":22,"falsos":14,"borde":50,"errorBorde":22,"errorOtros":14,"bloques":8,"puntos":[
    [17495,319643,3],[17502,319647,3],[17508,319701,3],[17513,319636,3],[17537,319735,3],[17549,319682,3],[17562,319618,0],[17566,320052,3],[17567,319694,3],[17569,319714,1],[17570,319751,3],[17572,319614,2],[17576,319709,1],[17577,319708,1],[17578,319710,3],[17585,319664,3],
    [17586,319695,3],[17588,319694,3],[17589,320058,3],[17593,319574,2],[18054,318105,0],[18132,318004,3],[18178,318387,0],[18181,318381,0],[18187,318041,0],[18195,318392,2],[18210,317977,3],[18210,317988,0],[18210,317996,0],[18215,317998,0],[18217,317998,0],[18251,317912,0],
    [18251,317917,0],[18328,317810,3],[18361,317947,3],[18425,317981,3]
  ]},
  "V_2000": {"kappa":0.487602873,"bosque":84,"n":460,"omitidos":20,"falsos":65,"borde":92,"errorBorde":33,"errorOtros":52,"bloques":8,"puntos":[
    [14881,317811,1],[14881,317814,1],[15082,316656,0],[15097,316692,2],[15099,316648,2],[15103,316700,0],[15115,316639,3],[15117,316639,3],[15151,316634,2],[15157,316650,2],[15187,316756,3],[15222,317272,3],[15241,317239,3],[15260,317216,3],[15265,317299,3],[15276,317286,3],
    [15278,317267,3],[15280,317295,2],[15324,317590,3],[15333,317261,0],[15337,317231,2],[15377,317262,0],[15378,317220,0],[15384,317298,3],[15385,317214,2],[15390,317564,0],[15391,317291,1],[15600,316682,0],[15601,316723,0],[15601,316731,0],[15601,316751,0],[15601,316791,3],
    [15602,316687,0],[15602,317129,2],[15603,316654,2],[15603,316666,0],[15604,316794,3],[15604,317077,0],[15608,316798,3],[15612,316777,0],[15612,317030,0],[15614,316699,0],[15615,317142,0],[15621,317130,2],[15633,316704,0],[15633,317012,0],[15634,316742,0],[15636,316772,2],
    [15636,317113,0],[15637,316783,0],[15644,316743,0],[15644,316770,1],[15646,316700,0],[15646,316734,0],[15647,316708,0],[15649,316706,0],[15655,316786,2],[15663,317100,0],[15677,316798,2],[15681,316793,2],[15683,317180,3],[15685,316762,0],[15690,316749,0],[15690,316755,0],
    [15696,317116,0],[15705,317189,3],[15706,317089,0],[15713,317164,2],[15716,317116,0],[15717,317168,2],[15718,317099,0],[15722,317096,0],[15730,316785,0],[15733,317149,0],[15744,317156,0],[15744,317174,0],[15745,317089,0],[15752,317069,2],[15761,317141,0],[15770,316789,0],
    [15775,317122,0],[15783,317140,0],[15784,316773,0],[15789,316766,0],[16040,317535,0]
  ]},
  "II_2020": {"kappa":0.515079796,"bosque":414,"n":934,"omitidos":125,"falsos":97,"borde":469,"errorBorde":181,"errorOtros":41,"bloques":7,"puntos":[
    [15661,314628,0],[15662,314630,0],[15674,314798,3],[15713,314635,2],[15722,314793,2],[15725,314619,2],[15729,314619,2],[15736,314710,0],[15736,314788,2],[15745,314667,0],[15752,314765,0],[15753,314650,0],[15754,314740,2],[15755,314687,2],[15755,314772,2],[15761,314749,0],
    [15764,314625,2],[15764,315015,3],[15765,314748,0],[15767,315013,3],[15769,314621,0],[15772,314618,2],[15772,314737,3],[15784,314773,3],[15788,314669,2],[15790,315028,2],[15794,314668,2],[15794,314670,3],[15796,315030,2],[15798,314731,0],[15798,315002,2],[15803,314724,0],
    [15804,314756,3],[15805,314678,2],[15805,314799,3],[15808,314626,1],[15810,314762,2],[15819,314713,3],[15823,314776,0],[15830,314635,2],[15835,314770,3],[15837,314749,3],[15843,314681,3],[15846,314719,3],[15856,314711,2],[15857,314658,2],[15858,314628,3],[15869,314709,0],
    [15881,314729,3],[15901,314789,3],[15904,314764,3],[15905,314701,0],[15907,314650,0],[15912,314640,1],[15923,314601,3],[15926,314628,3],[15928,314637,2],[15936,314724,3],[15942,314638,3],[15943,314682,3],[15951,314642,3],[15957,314630,0],[15959,314602,3],[15962,314708,3],
    [15969,314744,3],[15978,314692,3],[16006,314598,2],[16009,314598,2],[16011,314498,3],[16011,314552,0],[16012,314595,2],[16016,314456,2],[16019,314516,1],[16020,314516,1],[16023,314596,0],[16035,314415,0],[16040,314402,2],[16040,314520,3],[16050,314474,2],[16051,314543,3],
    [16054,314532,3],[16057,314437,2],[16064,314421,0],[16064,314517,3],[16066,314416,2],[16068,314534,3],[16074,314401,2],[16076,314566,3],[16082,314521,3],[16083,314532,3],[16093,314497,1],[16093,314535,3],[16095,314543,3],[16096,314505,3],[16096,314516,3],[16099,314445,3],
    [16100,314552,3],[16104,314544,2],[16112,314534,2],[16119,314428,3],[16121,314538,3],[16129,314483,0],[16134,314485,0],[16135,314535,3],[16137,314574,3],[16141,314466,2],[16141,314577,2],[16149,314515,3],[16154,314488,3],[16155,314559,3],[16160,314449,2],[16164,314491,3],
    [16164,314519,3],[16172,314516,3],[16178,314463,3],[16179,314555,3],[16181,314433,0],[16181,314593,2],[16182,314563,3],[16186,314556,2],[16188,314589,3],[16189,314530,2],[16200,315646,2],[16213,315659,0],[16220,315668,3],[16231,315640,3],[16235,315722,2],[16237,314341,2],
    [16239,314337,0],[16246,314296,3],[16246,314323,2],[16247,314297,3],[16247,314374,3],[16248,314265,1],[16250,314255,3],[16253,314297,2],[16253,314352,2],[16253,315658,2],[16254,314253,3],[16255,314356,3],[16258,315666,0],[16261,314239,3],[16261,314283,3],[16261,315616,2],
    [16262,314353,2],[16263,314330,2],[16263,315621,2],[16265,314291,3],[16266,315754,2],[16267,315634,2],[16267,315652,3],[16270,314348,0],[16271,315642,3],[16272,315629,0],[16274,314385,3],[16274,315616,2],[16274,315630,0],[16277,314231,3],[16278,314232,3],[16279,314266,2],
    [16279,314334,3],[16280,314289,3],[16281,314264,2],[16283,314308,3],[16284,314338,3],[16285,314214,3],[16285,314215,3],[16285,314260,3],[16289,314274,2],[16291,314304,3],[16291,314310,3],[16291,315755,3],[16294,314217,3],[16295,314330,3],[16300,314299,3],[16300,315749,2],
    [16302,314222,3],[16303,314221,3],[16303,315656,3],[16304,315655,3],[16307,314274,3],[16310,314237,1],[16310,314259,3],[16311,314229,2],[16311,314255,2],[16313,314212,3],[16314,314214,3],[16317,315654,3],[16318,315646,0],[16318,315655,2],[16319,314359,3],[16321,315663,3],
    [16322,314309,3],[16322,315704,0],[16326,314317,3],[16327,314299,3],[16327,315688,3],[16328,314345,0],[16333,315692,3],[16334,314200,3],[16334,315652,3],[16336,314298,3],[16336,314399,3],[16337,315692,3],[16338,315629,2],[16339,314247,3],[16339,314360,3],[16340,314204,3],
    [16341,314302,3],[16344,314312,1],[16357,315702,2],[16358,314352,3],[16359,314229,3],[16367,315649,3],[16368,315660,3],[16370,315616,2],[16371,315651,3],[16374,315630,2],[16375,315707,0],[16381,315606,2],[16389,314318,3],[16391,314323,3]
  ]},
  "II_2000": {"kappa":0.570347997,"bosque":339,"n":733,"omitidos":72,"falsos":85,"borde":268,"errorBorde":86,"errorOtros":71,"bloques":7,"puntos":[
    [15712,314728,1],[15724,314770,3],[15740,314639,3],[15752,314693,2],[15766,314724,2],[15781,314645,3],[15783,315019,1],[15790,315018,1],[15797,314797,0],[15803,314656,3],[15804,314755,0],[15813,314603,3],[15816,314723,3],[15817,314796,3],[15824,314786,3],[15830,314766,3],
    [15830,314784,3],[15838,314792,2],[15844,314660,0],[15845,314767,3],[15850,314744,0],[15851,314600,3],[15855,314646,3],[15855,314711,3],[15856,314641,3],[15857,314767,0],[15859,314621,0],[15860,314622,0],[15887,314602,3],[15904,314701,0],[15904,314708,0],[15905,314700,0],
    [15906,314738,3],[15922,314620,0],[15935,314622,3],[15949,314620,0],[15955,314604,3],[15961,314709,3],[15972,314798,0],[16011,314418,0],[16018,314489,2],[16020,314509,1],[16020,314596,0],[16023,314408,0],[16024,314449,0],[16025,314562,0],[16030,314462,2],[16049,314412,2],
    [16052,314567,0],[16054,314566,0],[16059,314415,2],[16061,314569,0],[16064,314558,0],[16064,314560,0],[16069,314400,3],[16072,314509,0],[16074,314499,0],[16088,314549,0],[16095,314407,0],[16109,314427,3],[16116,314539,3],[16119,314404,3],[16119,314476,0],[16124,314524,0],
    [16125,314496,0],[16128,314446,0],[16128,314551,3],[16129,314476,0],[16139,314476,0],[16139,314591,0],[16141,314552,3],[16146,314466,2],[16146,314491,2],[16149,314595,0],[16150,314454,3],[16150,314483,2],[16150,314558,3],[16151,314476,0],[16152,314446,3],[16162,314505,0],
    [16162,314535,0],[16172,314425,0],[16178,314462,3],[16191,314428,2],[16192,314541,2],[16196,314483,3],[16197,314479,3],[16198,314422,3],[16198,314479,1],[16204,315642,0],[16212,314368,3],[16213,314368,3],[16219,315659,2],[16221,314370,1],[16222,315650,2],[16223,314370,1],
    [16226,314353,3],[16227,314376,1],[16227,315696,3],[16230,314370,3],[16239,314372,3],[16241,314377,3],[16243,314325,0],[16246,314355,0],[16247,314289,3],[16247,314302,3],[16254,314263,3],[16257,314292,0],[16258,314310,2],[16262,314276,3],[16268,314312,0],[16268,314335,3],
    [16270,314345,0],[16271,314335,3],[16273,314265,0],[16275,314308,3],[16276,314334,3],[16279,314234,3],[16280,314339,3],[16283,314292,2],[16284,314218,2],[16284,314295,0],[16289,314221,0],[16289,314252,0],[16293,314227,0],[16293,314320,0],[16295,314207,0],[16308,314380,3],
    [16312,314211,2],[16313,314242,3],[16313,314297,0],[16314,314242,3],[16315,314304,0],[16316,314270,0],[16328,314284,0],[16335,314282,0],[16337,314303,3],[16338,314302,3],[16339,314292,2],[16340,314300,2],[16340,314305,0],[16342,314301,2],[16345,314267,3],[16350,314396,2],
    [16353,314365,0],[16361,314215,3],[16361,314216,3],[16365,314373,0],[16366,314354,0],[16374,314343,0],[16375,314341,0],[16395,314293,3],[16397,314290,3],[16398,314291,3],[16432,314592,3],[16432,314593,3],[16444,314595,3]
  ]},
  "VI_2015": {"kappa":0.571015574,"bosque":82,"n":575,"omitidos":26,"falsos":38,"borde":99,"errorBorde":37,"errorOtros":27,"bloques":10,"puntos":[
    [17456,320037,0],[17473,320017,3],[17494,320026,0],[17530,320087,3],[17531,319649,3],[17536,319722,3],[17543,319700,3],[17561,319614,0],[17564,319619,0],[17564,319735,3],[17568,320053,1],[17569,319651,3],[17572,319703,1],[17576,320055,3],[17581,319631,3],[17584,319702,3],
    [17584,319798,3],[17597,319764,3],[18011,319063,0],[18027,319053,3],[18051,319028,3],[18053,319066,2],[18057,319006,0],[18069,318086,0],[18077,319021,2],[18091,319008,2],[18097,318075,0],[18107,318060,3],[18130,319002,2],[18133,318047,0],[18168,318372,0],[18168,318390,0],
    [18175,318012,0],[18178,318370,0],[18179,318014,0],[18179,318390,0],[18181,318365,0],[18184,318368,0],[18184,318388,0],[18191,318367,0],[18192,318362,0],[18196,318042,0],[18198,318389,2],[18199,318312,0],[18229,317968,2],[18243,317921,3],[18247,317999,2],[18251,317951,2],
    [18254,317916,0],[18257,317967,2],[18269,317847,2],[18272,317929,2],[18281,317856,3],[18290,317938,0],[18291,317911,2],[18300,317891,2],[18300,317941,0],[18324,317862,3],[18325,317811,3],[18352,317939,3],[18353,317954,3],[18355,317858,3],[18356,317938,3],[18365,317942,3]
  ]},
  "IV_2020": {"kappa":0.572620782,"bosque":426,"n":1000,"omitidos":149,"falsos":54,"borde":398,"errorBorde":180,"errorOtros":23,"bloques":4,"puntos":[
    [17003,316184,3],[17007,316081,3],[17008,315778,3],[17009,316187,2],[17013,315777,3],[17017,315730,2],[17022,315778,2],[17022,316175,3],[17025,316025,3],[17026,315729,0],[17036,316083,0],[17041,316102,3],[17043,315633,0],[17044,316094,0],[17054,316056,3],[17059,315725,2],
    [17063,316008,2],[17065,316004,2],[17071,315702,3],[17073,315701,3],[17073,315704,3],[17074,315736,3],[17083,315733,0],[17086,315733,0],[17088,315733,0],[17090,316098,3],[17091,316097,3],[17094,316124,3],[17095,316030,3],[17097,316125,3],[17098,315689,0],[17100,315693,2],
    [17102,315707,0],[17102,316102,1],[17102,316104,3],[17104,316100,3],[17105,316102,3],[17107,315780,0],[17108,315693,0],[17108,316084,3],[17108,316103,3],[17108,316105,3],[17110,316082,3],[17111,315776,0],[17111,316082,3],[17111,316113,3],[17113,316017,3],[17114,316023,3],
    [17114,316111,3],[17116,316110,3],[17116,316153,3],[17117,316153,3],[17119,315777,3],[17124,316106,3],[17142,316148,3],[17154,315745,2],[17156,316151,3],[17158,316151,3],[17160,316004,2],[17161,316021,3],[17162,316152,3],[17162,316198,3],[17162,316199,3],[17163,315761,3],
    [17163,316198,3],[17164,316003,3],[17165,316017,3],[17166,316155,3],[17169,316000,2],[17170,315768,3],[17170,316167,3],[17171,315740,2],[17172,315697,3],[17173,315698,3],[17173,316166,3],[17173,316172,3],[17174,316170,3],[17174,316172,3],[17175,315680,3],[17176,315700,2],
    [17179,315749,3],[17180,316173,3],[17181,315750,2],[17181,316008,3],[17182,315742,2],[17182,316196,3],[17183,315689,3],[17183,315748,2],[17184,315749,2],[17185,316186,3],[17186,316197,3],[17187,316199,3],[17188,315755,3],[17188,316197,3],[17190,316183,2],[17191,315706,3],
    [17193,315709,3],[17193,316178,2],[17194,315706,3],[17194,315710,3],[17194,316025,3],[17194,316179,2],[17196,316012,3],[17196,316022,3],[17196,316027,3],[17197,316029,3],[17198,315749,3],[17198,316012,3],[17198,316185,3],[17198,316191,3],[17199,315770,3],[17202,316082,3],
    [17204,316001,3],[17204,316180,3],[17205,316084,2],[17206,316076,3],[17207,316177,3],[17212,316184,2],[17215,316082,2],[17215,316085,2],[17216,316082,2],[17218,316073,3],[17218,316198,3],[17219,316136,3],[17219,316143,3],[17220,316143,3],[17222,316144,3],[17223,316198,3],
    [17223,316199,3],[17225,316072,3],[17225,316080,3],[17225,316120,3],[17227,316072,3],[17227,316121,3],[17228,316123,3],[17229,316114,3],[17229,316115,3],[17231,316199,3],[17236,316041,2],[17239,316066,2],[17239,316092,3],[17240,316063,2],[17241,316090,3],[17246,316043,3],
    [17250,316044,2],[17252,316040,2],[17252,316082,3],[17254,316075,2],[17255,316035,2],[17257,316068,0],[17258,316084,2],[17259,316039,3],[17262,316081,2],[17270,316114,3],[17271,316082,2],[17291,316089,2],[17293,316088,2],[17294,316068,3],[17295,316068,3],[17306,316085,2],
    [17311,316185,2],[17313,316094,1],[17313,316096,1],[17313,316100,1],[17314,316047,3],[17314,316098,1],[17314,316099,1],[17314,316101,1],[17315,316021,3],[17315,316096,1],[17315,316098,1],[17316,316036,3],[17316,316052,3],[17316,316064,3],[17317,316066,3],[17320,316051,3],
    [17321,316046,2],[17321,316051,2],[17322,316051,2],[17322,316065,3],[17323,316051,3],[17323,316052,3],[17323,316089,1],[17326,316051,3],[17330,316079,3],[17331,316178,3],[17337,316117,3],[17339,316030,3],[17340,316198,3],[17348,316195,3],[17348,316196,3],[17352,316188,3],
    [17352,316189,3],[17354,316195,3],[17358,316193,3],[17360,316118,3],[17360,316179,3],[17360,316196,3],[17361,316118,3],[17362,316119,3],[17369,316122,3],[17369,316125,3],[17387,316053,3]
  ]},
  "II_2015": {"kappa":0.573727841,"bosque":404,"n":893,"omitidos":66,"falsos":125,"borde":359,"errorBorde":110,"errorOtros":81,"bloques":7,"puntos":[
    [15685,314609,2],[15690,314639,0],[15707,314644,2],[15711,314748,2],[15727,314772,3],[15729,314739,2],[15740,314769,3],[15741,314720,2],[15745,314753,0],[15751,314785,3],[15757,314745,0],[15760,314748,0],[15761,314798,3],[15762,314622,2],[15767,314790,2],[15770,314627,2],
    [15770,314740,3],[15770,314777,3],[15771,314742,3],[15773,314774,3],[15774,314787,0],[15778,314738,2],[15779,314657,0],[15781,314791,0],[15787,314621,0],[15789,314788,0],[15791,314768,2],[15791,314776,0],[15793,315014,2],[15796,314658,3],[15802,314625,3],[15807,314757,3],
    [15815,314694,2],[15816,314797,3],[15819,314763,2],[15820,314632,0],[15822,314650,2],[15827,314716,1],[15836,314690,3],[15836,314712,0],[15847,314683,3],[15847,314689,3],[15847,314718,3],[15871,314678,0],[15871,314768,0],[15872,314628,3],[15888,314646,0],[15901,314653,0],
    [15901,314738,2],[15905,314660,0],[15905,314752,0],[15907,314737,3],[15918,314604,3],[15929,314627,3],[15934,314606,3],[15935,314606,3],[15942,314768,3],[15943,314736,3],[15943,314765,0],[15949,314767,0],[15952,314737,3],[15953,314659,0],[15963,314707,3],[15964,314745,0],
    [15976,314611,3],[15977,314612,3],[15994,314715,2],[16002,314404,2],[16002,314428,2],[16003,314438,0],[16008,314415,2],[16015,314414,2],[16016,314453,0],[16020,314578,0],[16022,314433,3],[16022,314436,3],[16023,314448,0],[16024,314425,0],[16028,314427,2],[16032,314447,0],
    [16034,314492,2],[16036,314435,3],[16042,314425,0],[16053,314419,2],[16056,314409,0],[16056,314491,3],[16062,314409,0],[16080,314438,0],[16084,314445,2],[16085,314545,0],[16085,314564,0],[16086,314413,0],[16090,314443,0],[16098,314451,3],[16098,314552,0],[16104,314401,3],
    [16104,314461,2],[16110,314460,3],[16110,314502,0],[16111,314433,3],[16117,314428,3],[16121,314534,0],[16122,314461,0],[16126,314488,0],[16127,314488,0],[16131,314541,0],[16133,314495,0],[16137,314455,2],[16146,314485,0],[16147,314552,3],[16154,314597,0],[16160,314530,2],
    [16174,314597,0],[16177,314542,0],[16180,314550,3],[16183,314536,2],[16185,314590,0],[16197,314478,3],[16201,315644,0],[16202,314336,3],[16202,314339,3],[16206,315622,3],[16218,314382,3],[16223,314357,1],[16223,314364,2],[16224,314365,3],[16224,314374,1],[16224,315605,0],
    [16228,314352,3],[16228,315634,2],[16228,315690,3],[16231,314344,2],[16234,315658,0],[16241,314320,3],[16242,314321,3],[16245,314292,3],[16247,314336,2],[16248,315690,2],[16249,314289,3],[16250,315730,3],[16251,315725,3],[16252,314291,3],[16253,314351,0],[16256,315646,2],
    [16258,315639,2],[16267,315618,2],[16270,314352,0],[16275,314328,3],[16275,315626,2],[16276,314385,0],[16282,315705,0],[16285,315688,2],[16287,315715,2],[16294,314316,0],[16296,315639,0],[16302,315727,2],[16306,315655,3],[16311,314202,0],[16315,315672,0],[16317,315622,2],
    [16318,315642,2],[16319,314397,0],[16319,315615,0],[16319,315752,2],[16320,315746,3],[16321,315701,0],[16322,315706,0],[16324,315671,2],[16324,315692,2],[16327,314357,0],[16327,315643,0],[16327,315693,0],[16331,315652,3],[16340,315614,0],[16341,315741,2],[16343,315695,3],
    [16345,315610,0],[16348,315739,2],[16355,314236,0],[16357,314229,0],[16361,315620,3],[16364,315619,3],[16366,315658,3],[16367,314389,0],[16369,315625,3],[16374,315718,0],[16376,315717,0],[16379,315710,0],[16380,315714,0],[16381,315713,0],[16384,315692,0]
  ]},
  "V_2005": {"kappa":0.578142169,"bosque":23,"n":217,"omitidos":3,"falsos":20,"borde":35,"errorBorde":18,"errorOtros":5,"bloques":8,"puntos":[
    [15000,316639,2],[15000,316701,2],[15036,316617,2],[15040,316636,2],[15050,316664,2],[15052,316671,2],[15053,316648,2],[15093,316698,2],[15097,316743,2],[15128,316611,2],[15133,316612,3],[15138,316608,0],[15155,316787,3],[15157,316681,3],[15178,316766,2],[15600,316775,2],
    [15607,317040,2],[15608,316786,2],[15630,317046,0],[15706,317124,0],[15713,317123,0],[15742,316799,0],[15780,316776,2]
  ]},
  "IV_2010": {"kappa":0.589350181,"bosque":280,"n":780,"omitidos":102,"falsos":38,"borde":283,"errorBorde":106,"errorOtros":34,"bloques":4,"puntos":[
    [17004,316012,0],[17005,315634,0],[17005,315759,0],[17009,316108,0],[17012,316072,0],[17013,316111,0],[17013,316130,3],[17014,316130,3],[17015,316129,3],[17015,316130,3],[17016,316129,3],[17016,316130,3],[17017,316129,3],[17017,316130,3],[17017,316131,3],[17018,316129,3],
    [17018,316130,3],[17018,316131,3],[17019,316129,3],[17019,316131,3],[17020,316131,3],[17021,316131,3],[17022,316058,3],[17022,316059,3],[17022,316060,3],[17022,316061,3],[17023,316058,3],[17023,316059,3],[17023,316060,3],[17024,316058,3],[17024,316059,3],[17024,316060,3],
    [17025,316058,3],[17025,316063,3],[17025,316064,3],[17025,316065,3],[17026,315753,0],[17026,316063,3],[17026,316064,3],[17026,316065,3],[17027,316063,3],[17027,316064,3],[17028,315613,0],[17028,316063,3],[17028,316064,3],[17029,316062,3],[17029,316063,3],[17030,316061,3],
    [17036,316051,0],[17040,316005,0],[17054,316004,0],[17054,316006,0],[17068,315741,0],[17070,315701,3],[17070,315702,3],[17071,315699,3],[17071,315700,3],[17071,315701,3],[17071,315702,3],[17071,315703,3],[17072,315700,3],[17072,315701,3],[17072,315703,3],[17072,315704,3],
    [17073,315702,3],[17073,315703,3],[17073,315704,3],[17073,316081,0],[17074,315701,3],[17074,315702,3],[17074,315704,3],[17075,315702,3],[17086,315732,0],[17094,316139,0],[17096,316117,3],[17097,316116,3],[17097,316117,3],[17097,316118,3],[17098,316116,3],[17098,316117,3],
    [17098,316118,3],[17099,316116,3],[17099,316117,3],[17099,316118,3],[17100,315738,0],[17100,316116,3],[17100,316117,3],[17100,316118,3],[17101,316117,3],[17103,316045,0],[17108,315782,0],[17113,316040,3],[17113,316041,3],[17114,316040,3],[17114,316041,3],[17115,316040,3],
    [17116,316040,3],[17117,316039,3],[17117,316040,3],[17117,316041,3],[17117,316042,3],[17118,316039,3],[17118,316040,3],[17118,316041,3],[17119,316038,3],[17119,316039,3],[17119,316040,3],[17120,316038,3],[17120,316039,3],[17180,315750,3],[17181,315750,3],[17181,315751,3],
    [17183,315748,2],[17192,315749,3],[17193,315752,3],[17235,316068,0],[17238,316038,0],[17239,316037,0],[17240,316094,3],[17240,316095,3],[17241,316068,0],[17241,316094,3],[17241,316095,3],[17242,316091,3],[17242,316095,3],[17244,316092,3],[17268,316062,0],[17279,316079,0],
    [17290,316072,0],[17308,316069,0],[17311,316189,0],[17312,316092,0],[17315,316088,0],[17318,316031,0],[17318,316101,0],[17325,316050,2],[17330,316092,0],[17337,316035,2],[17337,316111,2],[17366,316091,0]
  ]},
  "VII_2000": {"kappa":0.594513168,"bosque":207,"n":624,"omitidos":63,"falsos":47,"borde":176,"errorBorde":75,"errorOtros":35,"bloques":16,"puntos":[
    [13981,319170,3],[14046,319222,0],[14076,319208,3],[14088,319283,0],[14178,319521,0],[14404,319808,3],[14416,319842,3],[14430,319919,0],[14442,319849,3],[14445,319842,3],[14460,318621,2],[14616,319073,3],[14623,319023,0],[14628,318545,3],[14648,319181,3],[14649,318568,3],
    [14650,318503,3],[14653,319064,0],[14660,318530,3],[14667,319127,2],[14670,318467,3],[14684,318442,2],[14694,319156,3],[14697,319136,2],[14707,319027,3],[14715,318562,3],[14716,318501,3],[14723,318455,3],[14731,319048,2],[14735,319046,0],[14736,319090,3],[14736,319181,3],
    [14739,318550,3],[14740,319122,3],[14766,318438,3],[14772,319035,3],[14775,318439,1],[14792,319066,1],[14793,318512,3],[14803,319772,0],[14810,319729,0],[14829,319741,2],[14830,319655,3],[14864,318372,2],[14872,318324,3],[14872,318398,0],[14896,318365,3],[14899,318356,3],
    [14899,318360,3],[14901,318224,3],[14906,318246,3],[14908,318246,3],[14912,318394,2],[14915,318388,3],[14940,318364,3],[14945,318219,3],[14948,318216,3],[14949,318253,3],[14968,318386,3],[14984,318249,1],[14987,318296,3],[14993,318303,3],[15004,318601,2],[15004,318609,2],
    [15011,318568,3],[15013,318593,1],[15018,318459,3],[15018,318506,3],[15018,318550,3],[15020,318748,2],[15023,318614,2],[15027,318617,1],[15035,318588,3],[15035,318647,2],[15048,318480,0],[15055,318537,2],[15059,318565,0],[15066,318503,0],[15068,318580,2],[15071,318616,0],
    [15078,318530,2],[15078,318584,2],[15092,318460,3],[15109,318709,0],[15117,318469,2],[15128,318636,3],[15156,318645,2],[15174,318531,0],[15175,318404,3],[15184,318437,3],[15193,318575,0],[15212,318275,1],[15220,318250,3],[15222,318386,3],[15226,318233,0],[15265,318209,0],
    [15272,318303,1],[15273,318296,3],[15277,318241,3],[15289,318342,3],[15305,318206,0],[15315,318211,0],[15348,318202,0],[15447,318348,0],[15457,318341,0],[15457,318380,0],[15465,318525,0],[15471,318369,3],[15476,318423,0],[15516,318369,0]
  ]},
  "VI_2005": {"kappa":0.600138181,"bosque":61,"n":463,"omitidos":24,"falsos":16,"borde":58,"errorBorde":19,"errorOtros":21,"bloques":9,"puntos":[
    [17457,320038,0],[17464,320012,0],[17468,320014,2],[17492,320039,3],[17499,319644,3],[17529,319730,1],[17530,320001,1],[17539,319727,3],[17556,319744,3],[17557,319618,0],[17559,319663,1],[17560,319679,1],[17564,319705,3],[17564,319715,1],[17568,319611,0],[17574,319609,0],
    [17577,319697,1],[17577,319700,1],[17590,319695,3],[17597,319580,3],[17599,319768,3],[18162,318377,0],[18171,318377,0],[18172,318368,0],[18180,318380,0],[18213,317967,2],[18215,317995,0],[18236,317925,3],[18241,317995,2],[18249,317848,0],[18267,317812,3],[18292,317949,2],
    [18312,317821,0],[18322,317860,1],[18324,317811,3],[18328,317813,3],[18335,317855,1],[18362,317851,3],[18532,317986,3],[18549,317994,3]
  ]},
  "II_2005": {"kappa":0.616245623,"bosque":308,"n":722,"omitidos":64,"falsos":72,"borde":192,"errorBorde":63,"errorOtros":73,"bloques":7,"puntos":[
    [15655,314620,0],[15657,314619,2],[15721,314728,3],[15727,314752,2],[15743,314665,0],[15753,314743,0],[15754,314635,3],[15758,314759,1],[15776,314749,3],[15777,314618,0],[15795,314706,0],[15805,314760,1],[15821,314723,3],[15825,314666,0],[15825,314733,3],[15825,314787,3],
    [15826,314716,1],[15826,314734,3],[15827,314718,3],[15836,314790,3],[15839,314712,0],[15852,314679,0],[15854,314678,0],[15859,314633,0],[15866,314656,3],[15885,314655,0],[15893,314647,2],[15894,314733,3],[15896,314733,3],[15898,314735,3],[15944,314718,0],[15944,314769,0],
    [15960,314704,3],[15960,314706,1],[15976,314679,3],[16006,314531,3],[16012,314505,2],[16012,314508,0],[16013,314586,0],[16017,314500,3],[16019,314572,0],[16021,314438,2],[16025,314539,0],[16048,314487,0],[16050,314578,0],[16067,314472,2],[16071,314481,0],[16077,314407,0],
    [16089,314442,0],[16090,314515,3],[16092,314519,2],[16101,314504,0],[16111,314424,3],[16111,314493,0],[16115,314427,3],[16117,314415,0],[16119,314426,1],[16125,314484,3],[16127,314550,3],[16130,314442,3],[16130,314550,3],[16135,314596,0],[16140,314458,1],[16141,314553,3],
    [16143,314589,0],[16150,314486,2],[16156,314556,3],[16157,314561,3],[16158,314554,3],[16160,314487,0],[16161,314553,1],[16161,314557,3],[16162,314477,3],[16163,314460,3],[16164,314550,1],[16167,314433,0],[16175,314544,0],[16179,314595,0],[16180,314559,3],[16187,314429,3],
    [16197,314426,3],[16201,314335,3],[16206,315632,0],[16213,314372,3],[16222,314366,1],[16223,314363,2],[16223,314367,1],[16223,314372,1],[16225,314368,3],[16225,315638,0],[16227,315698,3],[16228,314375,1],[16229,314335,3],[16230,315690,3],[16231,315701,3],[16232,315667,3],
    [16232,315706,3],[16234,314373,3],[16240,314366,0],[16240,314376,3],[16242,314343,0],[16243,314396,3],[16249,315742,0],[16250,314373,0],[16252,315744,0],[16255,314393,3],[16256,314296,0],[16257,314292,2],[16260,314312,2],[16262,314322,3],[16266,314311,0],[16273,314203,3],
    [16279,315694,0],[16285,314257,0],[16286,314253,0],[16290,315614,1],[16293,314242,0],[16300,314202,0],[16300,314235,0],[16311,314238,0],[16318,315749,0],[16321,314257,0],[16323,314341,0],[16323,315741,0],[16324,314290,0],[16326,314342,0],[16328,314291,0],[16335,315687,0],
    [16336,314300,3],[16339,315688,0],[16347,314338,0],[16349,314313,0],[16351,314386,0],[16355,314396,2],[16358,314295,0],[16361,314325,3]
  ]},
  "VI_2000": {"kappa":0.617026461,"bosque":90,"n":542,"omitidos":28,"falsos":30,"borde":90,"errorBorde":30,"errorOtros":28,"bloques":10,"puntos":[
    [17477,320017,3],[17478,320016,3],[17490,319646,2],[17495,320030,3],[17500,320019,3],[17500,320041,1],[17503,320040,1],[17521,319731,3],[17529,320003,1],[17531,319666,3],[17537,319719,3],[17555,320028,3],[17557,319718,3],[17560,319687,1],[17564,319695,3],[17576,319711,3],
    [17593,319579,2],[17594,319734,3],[17596,319613,3],[17597,320001,3],[18000,319128,0],[18013,319130,0],[18018,319021,0],[18019,319080,2],[18031,319034,0],[18037,319037,0],[18037,319053,0],[18045,319008,0],[18050,319023,3],[18051,319022,3],[18057,319061,0],[18060,319010,0],
    [18074,319010,0],[18075,319010,0],[18086,319021,0],[18098,318067,0],[18102,319017,0],[18164,318039,0],[18183,318039,0],[18187,318358,0],[18193,318023,3],[18206,317978,3],[18223,317997,0],[18248,317958,2],[18261,317980,2],[18263,317846,3],[18276,317844,2],[18277,317901,0],
    [18288,317898,2],[18294,317855,3],[18318,317842,1],[18338,317855,1],[18360,317955,0],[18361,317965,0],[18444,317878,3],[18509,317995,0],[18530,317998,2],[18531,317984,3]
  ]},
  "V_2020": {"kappa":0.636631813,"bosque":106,"n":429,"omitidos":29,"falsos":29,"borde":138,"errorBorde":49,"errorOtros":9,"bloques":9,"puntos":[
    [14947,317899,0],[14951,317879,2],[15000,316621,3],[15035,316627,3],[15084,316654,2],[15084,317593,2],[15089,316647,2],[15102,316669,2],[15127,316613,3],[15130,316619,3],[15140,316663,3],[15143,316605,0],[15153,316619,2],[15155,316647,2],[15170,316710,3],[15174,316798,2],
    [15176,316746,2],[15179,316628,2],[15180,316633,2],[15189,316793,0],[15200,317579,2],[15203,317597,2],[15213,317582,0],[15227,317230,0],[15307,317208,2],[15344,317598,2],[15354,317218,0],[15383,317223,0],[15604,317063,0],[15608,316776,2],[15612,317024,3],[15614,317044,3],
    [15626,316789,3],[15626,317002,3],[15631,317005,3],[15642,316755,3],[15643,317005,0],[15645,317012,3],[15660,317027,3],[15668,317105,3],[15680,316756,2],[15682,317009,3],[15698,317034,3],[15711,317083,3],[15740,316757,3],[15745,316771,3],[15748,316763,3],[15760,316739,2],
    [15760,316797,3],[15763,317078,3],[15768,316776,3],[15774,317131,2],[15785,317110,2],[15793,317049,3],[15798,317077,3],[16046,317463,3],[16067,317516,3],[16068,317497,3]
  ]},
  "II_2010": {"kappa":0.640580107,"bosque":252,"n":639,"omitidos":47,"falsos":64,"borde":214,"errorBorde":67,"errorOtros":44,"bloques":7,"puntos":[
    [15711,314610,2],[15715,314732,3],[15717,314610,3],[15736,314629,2],[15739,314692,2],[15754,314779,2],[15754,314786,3],[15764,314753,0],[15765,315011,3],[15766,314620,0],[15766,315006,2],[15775,314703,2],[15779,314717,3],[15781,314719,2],[15782,314770,0],[15787,314771,0],
    [15789,314687,0],[15794,314771,3],[15800,314732,0],[15826,314798,2],[15827,314718,1],[15828,314607,3],[15828,314626,0],[15830,314623,0],[15836,314750,3],[15837,314712,0],[15838,314768,3],[15842,314658,0],[15843,314770,3],[15847,314629,3],[15849,314720,1],[15855,314665,0],
    [15856,314630,2],[15857,314665,0],[15867,314763,0],[15868,314635,3],[15875,314603,3],[15880,314735,0],[15899,314605,3],[15903,314606,3],[15923,314642,3],[15936,314607,3],[15947,314766,0],[15956,314717,0],[15962,314718,2],[15978,314711,3],[15992,314648,3],[16002,314487,3],
    [16015,314549,3],[16020,314581,2],[16024,314431,0],[16024,314437,2],[16029,314494,3],[16033,314546,0],[16047,314568,2],[16049,314434,2],[16051,314425,2],[16052,314486,0],[16053,314551,0],[16069,314468,2],[16077,314545,2],[16094,314444,2],[16124,314442,3],[16129,314442,1],
    [16149,314592,0],[16150,314516,0],[16151,314459,3],[16151,314471,0],[16162,314460,3],[16165,314454,0],[16170,314437,3],[16170,314448,0],[16175,314594,0],[16178,314541,2],[16178,314593,0],[16189,314591,0],[16192,314541,2],[16197,314479,3],[16214,314390,3],[16218,314368,3],
    [16218,314370,1],[16220,314354,3],[16221,314357,1],[16223,314352,3],[16225,314371,3],[16229,314344,2],[16233,315668,3],[16236,315735,3],[16239,314356,0],[16242,314334,2],[16243,314322,3],[16244,314269,0],[16246,314355,0],[16249,314264,2],[16250,315729,3],[16251,315725,3],
    [16252,314292,3],[16254,314294,3],[16254,315709,3],[16256,314281,0],[16256,314315,2],[16266,314299,0],[16277,314270,0],[16291,314212,0],[16298,314239,0],[16304,314271,0],[16328,315742,3],[16351,315692,3],[16353,315676,2],[16361,314395,0],[16396,314313,0]
  ]},
  "I_2020": {"kappa":0.642950274,"bosque":451,"n":1000,"omitidos":72,"falsos":106,"borde":440,"errorBorde":138,"errorOtros":40,"bloques":11,"puntos":[
    [16810,313882,2],[16812,313818,0],[16812,313874,2],[16813,313835,2],[16828,313961,3],[16829,313919,0],[16830,313924,3],[16849,313944,2],[16853,313781,2],[16853,313798,2],[16856,313932,3],[16866,313806,2],[16877,313821,3],[16880,313786,2],[16880,313976,3],[16883,313982,2],
    [16884,313791,2],[16886,313848,3],[16887,313832,3],[16890,313978,2],[16891,313855,3],[16892,313841,3],[16892,313848,3],[16892,313854,3],[16893,313964,3],[16895,313879,3],[16897,313980,2],[16900,313904,3],[16913,313853,3],[16921,313783,2],[16924,313945,2],[16927,313893,2],
    [16932,313818,0],[16939,313780,3],[16946,313997,2],[16948,313865,2],[16951,313916,2],[16953,313925,2],[16961,313909,0],[16962,313939,2],[16962,313942,2],[16988,313871,0],[16989,313888,2],[16991,313943,2],[16992,313941,2],[16993,313964,0],[16998,313936,2],[17001,313996,2],
    [17005,314154,2],[17008,314103,0],[17009,314307,2],[17011,314288,0],[17013,314345,0],[17020,313977,0],[17021,314091,2],[17022,313985,2],[17023,314132,0],[17026,313984,2],[17030,314167,0],[17031,314061,2],[17036,314001,3],[17037,314165,3],[17038,314080,2],[17043,313847,0],
    [17043,314115,0],[17044,313957,0],[17045,313910,0],[17048,314357,2],[17049,314089,2],[17052,314339,2],[17062,313972,3],[17063,313817,2],[17070,313851,2],[17079,313820,0],[17087,313938,0],[17095,314367,2],[17106,314376,2],[17127,314373,3],[17133,314254,2],[17134,313918,0],
    [17137,314392,2],[17140,314039,0],[17142,314383,2],[17144,313913,2],[17144,314360,2],[17146,313842,0],[17146,314181,0],[17149,314315,0],[17154,314019,0],[17159,314362,0],[17160,313903,0],[17161,314376,2],[17169,314389,2],[17178,313876,0],[17179,314049,0],[17184,313894,0],
    [17188,314260,2],[17189,314168,0],[17190,314288,2],[17191,314138,2],[17192,314331,0],[17195,313798,2],[17195,314384,2],[17196,313768,0],[17197,313942,0],[17197,314254,2],[17197,314360,2],[17197,314388,2],[17201,313780,2],[17215,313774,0],[17221,314753,3],[17230,314741,3],
    [17255,314794,3],[17268,313795,2],[17269,313794,2],[17269,314793,3],[17300,314702,3],[17303,314702,3],[17304,314701,3],[17306,314725,3],[17310,314724,3],[17311,314715,3],[17311,314754,3],[17313,314699,1],[17317,314702,3],[17331,314679,3],[17335,314680,3],[17337,314681,3],
    [17339,314718,3],[17340,314762,3],[17359,314677,1],[17364,314670,1],[17364,314681,3],[17368,314758,2],[17374,314762,3],[17411,314744,3],[17421,314779,2],[17423,315001,3],[17427,314777,2],[17438,315002,3],[17451,315011,3],[17456,315007,2],[17458,315081,3],[17462,315011,2],
    [17470,315113,2],[17471,315019,2],[17475,315138,3],[17478,315130,2],[17482,315045,3],[17492,315005,0],[17494,314770,3],[17499,315052,3],[17500,314760,2],[17507,314794,2],[17507,315127,3],[17509,315084,3],[17510,315050,3],[17512,314735,3],[17513,314740,3],[17522,315059,0],
    [17526,314758,3],[17526,315175,2],[17533,314742,3],[17536,315196,3],[17537,315116,3],[17538,314793,0],[17540,314767,3],[17556,315139,3],[17560,315138,3],[17561,315063,3],[17571,315126,3],[17575,315193,3],[17576,315191,3],[17576,315194,3],[17583,315051,3],[17585,314744,3],
    [17585,315111,3],[17595,315130,3]
  ]},
  "V_2015": {"kappa":0.697234934,"bosque":313,"n":764,"omitidos":29,"falsos":86,"borde":226,"errorBorde":77,"errorOtros":38,"bloques":10,"puntos":[
    [14884,317920,3],[14892,317908,2],[14917,317852,2],[14941,317892,2],[15003,316677,0],[15007,316671,3],[15017,316687,3],[15023,317483,2],[15029,316617,3],[15030,317463,3],[15031,316683,2],[15044,316627,2],[15044,316654,2],[15061,316608,2],[15066,316606,3],[15072,316661,2],
    [15094,316738,3],[15095,316667,2],[15100,316654,0],[15107,316653,0],[15113,316649,2],[15113,316781,0],[15149,316638,3],[15150,316638,3],[15165,316732,3],[15167,317583,2],[15173,316611,3],[15180,316717,3],[15188,316732,3],[15189,316755,2],[15194,316710,2],[15195,316712,0],
    [15197,316647,2],[15203,317240,2],[15270,317521,2],[15272,317331,2],[15275,317343,0],[15277,317334,0],[15279,317317,0],[15281,317323,0],[15282,317317,0],[15282,317566,2],[15292,317520,2],[15301,317574,3],[15301,317577,3],[15304,317553,2],[15306,317543,2],[15311,317303,0],
    [15316,317293,2],[15320,317304,0],[15323,317531,2],[15327,317554,2],[15334,317397,2],[15338,317228,0],[15339,317554,2],[15341,317284,0],[15347,317200,3],[15351,317262,0],[15351,317265,0],[15352,317393,0],[15353,317212,3],[15354,317223,0],[15354,317250,3],[15361,317284,2],
    [15373,317249,0],[15374,317215,0],[15374,317580,0],[15376,317560,0],[15380,317300,0],[15381,317581,2],[15384,317486,2],[15387,317210,2],[15390,317502,0],[15391,317317,2],[15392,317250,2],[15393,317330,2],[15395,317572,0],[15605,316651,3],[15608,316710,3],[15608,317147,2],
    [15612,316639,2],[15619,317016,3],[15630,316714,0],[15632,317193,2],[15637,316784,2],[15638,316676,3],[15638,317036,3],[15646,317126,2],[15654,317186,3],[15658,317138,2],[15668,316736,3],[15672,316784,2],[15678,316784,2],[15689,316747,0],[15696,317118,2],[15698,316798,0],
    [15707,316774,0],[15708,316775,0],[15719,317163,2],[15726,317145,0],[15753,316751,3],[15765,317105,2],[15770,317114,0],[15774,316729,2],[15782,317078,0],[15784,316785,0],[15785,317085,0],[15786,317121,2],[15788,317056,0],[15789,317059,0],[16014,317597,3],[16016,317508,0],
    [16016,317574,3],[16018,317500,2],[16033,317507,3]
  ]},
  "VIII_2000": {"kappa":0.698587813,"bosque":274,"n":718,"omitidos":65,"falsos":35,"borde":211,"errorBorde":64,"errorOtros":36,"bloques":17,"puntos":[
    [13224,321216,3],[13260,321226,0],[13334,321202,2],[13424,321373,1],[13426,321368,1],[13438,321387,3],[13461,321359,0],[13468,321227,0],[13481,321277,0],[13484,321295,0],[13488,321349,3],[13535,321237,1],[13547,321226,1],[13551,321261,3],[13553,321290,1],[13555,321212,3],
    [13560,321388,2],[13571,321289,3],[13571,321294,3],[13573,321355,3],[13578,321319,0],[13599,321256,2],[13603,320618,1],[13614,320710,2],[13615,320023,3],[13620,320147,2],[13620,320730,2],[13621,320021,1],[13633,321239,3],[13636,320784,3],[13641,320090,0],[13656,320767,2],
    [13656,321275,1],[13657,320179,2],[13664,320066,3],[13666,321231,0],[13667,321279,3],[13675,320141,0],[13693,321260,2],[13697,321243,3],[13704,320746,1],[13706,320208,0],[13741,320692,3],[13743,320653,3],[13757,320647,3],[13763,320168,2],[13783,320042,3],[13793,320052,3],
    [14007,320201,3],[14010,321144,2],[14011,321092,2],[14015,321257,2],[14019,320219,2],[14021,321287,3],[14027,321991,2],[14028,321035,3],[14028,321256,2],[14033,321916,1],[14036,321157,3],[14038,321914,1],[14047,321004,2],[14053,321988,1],[14055,321921,1],[14056,321993,1],
    [14063,321864,3],[14064,321964,3],[14068,321052,3],[14069,321150,2],[14072,321953,3],[14080,321189,3],[14084,321971,3],[14087,321858,1],[14090,320156,2],[14094,320200,2],[14099,321174,1],[14104,320017,2],[14108,320035,2],[14108,321080,3],[14112,320161,2],[14114,321049,1],
    [14114,321907,3],[14116,321258,3],[14118,321021,3],[14120,320033,0],[14120,321824,3],[14124,321044,3],[14125,321080,1],[14132,321076,3],[14133,321245,1],[14136,321996,1],[14147,321244,3],[14148,321064,1],[14157,320128,3],[14157,321182,1],[14161,321199,3],[14163,320217,2],
    [14169,321378,1],[14183,321938,1],[14403,321791,1],[14408,321631,3]
  ]},
  "VII_2020": {"kappa":0.718847224,"bosque":117,"n":505,"omitidos":24,"falsos":27,"borde":132,"errorBorde":41,"errorOtros":10,"bloques":15,"puntos":[
    [14144,319216,0],[14149,319552,2],[14150,319209,2],[14161,319200,2],[14175,319574,2],[14607,318494,3],[14620,318546,3],[14643,319193,2],[14644,319057,3],[14676,319122,2],[14710,319196,2],[14716,318475,3],[14734,319093,3],[14736,319184,3],[14753,318497,3],[14833,318290,2],
    [14861,319708,0],[14892,318311,3],[14906,318337,0],[14994,318297,2],[15003,318658,2],[15004,318647,2],[15024,318467,3],[15031,318591,2],[15033,318409,3],[15043,318438,3],[15115,318454,2],[15120,318490,2],[15122,318425,3],[15148,318435,2],[15191,318696,3],[15199,318604,2],
    [15210,318293,3],[15275,318235,2],[15336,318289,0],[15354,318216,0],[15365,318278,3],[15401,318486,0],[15410,318575,0],[15422,318368,3],[15439,318514,3],[15442,318440,2],[15451,318400,2],[15470,318469,3],[15485,318340,3],[15498,318381,3],[15503,318392,0],[15568,318340,1],
    [15585,318386,3],[15588,318340,1],[15594,318434,3]
  ]},
  "VIII_2020": {"kappa":0.720427291,"bosque":171,"n":565,"omitidos":28,"falsos":40,"borde":175,"errorBorde":55,"errorOtros":13,"bloques":15,"puntos":[
    [13400,321380,3],[13420,321360,3],[13426,321374,2],[13439,321370,2],[13443,321362,2],[13532,321362,0],[13546,321256,3],[13576,321389,2],[13597,321326,0],[13603,320740,3],[13603,321242,0],[13612,320635,2],[13616,320637,2],[13619,320759,3],[13631,320644,1],[13634,320779,3],
    [13638,320028,2],[13642,320161,3],[13666,320627,2],[13672,320157,2],[13680,320696,2],[13693,320614,2],[13699,320759,3],[13713,320773,3],[13721,320092,3],[13740,320126,2],[13752,320135,3],[13772,321232,0],[13778,320080,3],[13788,320647,2],[13789,320009,1],[14001,320224,3],
    [14017,321011,3],[14024,321939,2],[14027,320243,2],[14031,321255,2],[14032,321235,2],[14037,321238,2],[14043,321065,2],[14045,321066,2],[14046,321039,3],[14051,320221,2],[14054,321961,0],[14060,320190,2],[14060,321944,2],[14064,321282,2],[14073,321877,0],[14078,320179,2],
    [14082,321859,3],[14091,321034,3],[14093,321141,0],[14095,321849,3],[14103,320170,2],[14103,320213,0],[14104,321182,3],[14113,321099,3],[14118,321909,2],[14121,321086,3],[14126,321958,0],[14136,321327,3],[14137,321148,3],[14146,321107,2],[14168,320212,2],[14168,321138,3],
    [14172,320199,1],[14175,320217,2],[14188,321965,2],[14408,321755,1]
  ]},
  "VIII_2005": {"kappa":0.720886302,"bosque":210,"n":539,"omitidos":40,"falsos":31,"borde":174,"errorBorde":54,"errorOtros":17,"bloques":15,"puntos":[
    [13255,321241,3],[13402,321258,2],[13409,321370,2],[13416,321260,2],[13461,321308,2],[13483,321279,2],[13549,321254,1],[13551,321357,0],[13558,321258,3],[13604,320692,0],[13616,320629,1],[13619,320132,2],[13624,320066,3],[13631,320120,3],[13636,320184,2],[13636,321258,3],
    [13643,320032,0],[13643,320634,0],[13648,321258,2],[13649,321271,3],[13652,321304,2],[13663,320752,1],[13680,320649,3],[13685,320162,2],[13688,320112,3],[13690,320164,3],[13703,320722,3],[13705,321278,0],[13707,320185,2],[13709,321243,3],[13712,321239,2],[13713,320144,3],
    [13713,320647,3],[13723,320236,2],[13743,320073,3],[13751,320694,3],[13753,320053,2],[13753,321383,1],[13772,320697,3],[13776,321325,2],[13779,320171,3],[13784,320167,1],[13786,320178,1],[13788,320047,3],[13789,320654,2],[13791,320271,2],[13794,321372,2],[13926,319990,2],
    [14003,321962,2],[14005,320225,3],[14018,321158,1],[14053,320222,3],[14054,321929,3],[14060,321994,1],[14063,321964,2],[14088,321975,3],[14103,321099,3],[14104,320008,3],[14108,320135,0],[14120,320032,2],[14120,321238,3],[14121,321889,3],[14122,321067,1],[14125,320005,2],
    [14125,321339,1],[14128,320059,3],[14141,321341,3],[14142,321210,3],[14158,320251,3],[14159,321988,2],[14191,321914,0]
  ]},
  "VII_2005": {"kappa":0.726424057,"bosque":90,"n":358,"omitidos":18,"falsos":19,"borde":77,"errorBorde":24,"errorOtros":13,"bloques":14,"puntos":[
    [13983,319129,2],[13984,319149,3],[14067,319225,2],[14409,319962,0],[14421,319968,3],[14424,319803,0],[14512,318602,2],[14520,318630,3],[14605,319058,3],[14617,319038,2],[14621,318473,3],[14623,318474,3],[14639,319099,2],[14652,318500,3],[14700,319125,0],[14785,319079,0],
    [14836,318299,3],[14853,319657,3],[14854,319659,3],[14869,319659,3],[14894,319674,3],[14914,318305,3],[14938,318279,0],[14988,318334,0],[15001,318619,1],[15036,318533,1],[15041,318514,2],[15063,318554,2],[15259,318383,0],[15363,318271,3],[15459,318367,3],[15477,318400,0],
    [15482,318348,0],[15498,318392,0],[15528,318372,2],[15542,318536,0],[15585,318337,3]
  ]},
  "I_2000": {"kappa":0.742,"bosque":500,"n":1000,"omitidos":65,"falsos":64,"borde":385,"errorBorde":80,"errorOtros":49,"bloques":11,"puntos":[
    [16817,313937,3],[16830,313885,0],[16837,313994,1],[16837,313996,3],[16838,313969,3],[16842,313895,1],[16843,313832,1],[16846,313835,3],[16850,313903,3],[16856,313852,2],[16859,313933,0],[16863,313812,3],[16864,313993,3],[16877,313832,1],[16877,313869,3],[16878,313833,1],
    [16888,313815,3],[16889,313977,2],[16893,313841,1],[16896,313981,0],[16900,313772,3],[16908,313817,3],[16909,313850,1],[16910,313819,3],[16914,313908,0],[16915,313921,1],[16916,313909,0],[16917,313918,3],[16920,313898,2],[16930,313896,3],[16931,313881,1],[16933,313900,3],
    [16950,313979,0],[16967,313898,3],[16968,313890,2],[16974,313997,1],[16986,313893,0],[16990,313830,0],[16991,313830,0],[16991,313872,0],[16994,313794,0],[17001,313996,0],[17001,314062,0],[17006,314393,0],[17012,313932,0],[17014,314262,0],[17015,314327,3],[17016,313906,0],
    [17018,313801,0],[17018,314089,2],[17019,314094,2],[17019,314195,3],[17024,314358,0],[17027,314337,3],[17027,314390,0],[17028,313802,0],[17028,314317,3],[17029,313942,0],[17037,314330,3],[17040,314298,2],[17043,314085,3],[17052,314069,0],[17054,314335,0],[17055,313869,0],
    [17064,314016,0],[17066,313969,2],[17066,314357,2],[17068,314392,2],[17069,313905,3],[17077,314369,2],[17108,313967,0],[17108,314389,2],[17109,314344,2],[17116,314358,0],[17136,314339,2],[17144,314390,2],[17148,314196,3],[17150,314353,2],[17154,313887,2],[17155,314387,0],
    [17157,314379,2],[17158,314185,3],[17158,314376,0],[17166,314258,2],[17168,314158,3],[17170,314182,0],[17173,313905,2],[17182,313852,1],[17182,314288,3],[17184,313851,1],[17187,313926,2],[17188,314331,0],[17195,313764,3],[17196,313955,0],[17196,314287,2],[17198,314387,2],
    [17199,314246,3],[17262,314690,3],[17263,313798,2],[17271,313790,2],[17275,313778,3],[17296,314685,3],[17297,314678,3],[17299,314687,3],[17299,314697,3],[17309,314673,3],[17310,314676,3],[17324,314686,3],[17364,314604,3],[17365,314600,2],[17366,314693,3],[17410,314742,3],
    [17446,315006,0],[17460,315003,2],[17461,315043,0],[17467,315079,0],[17468,315058,0],[17490,314783,3],[17491,314753,3],[17507,314765,3],[17518,315170,3],[17522,314792,3],[17527,314764,3],[17537,314758,3],[17542,314734,3],[17561,315027,3],[17579,315197,3],[17619,313943,3],
    [17623,313995,3]
  ]},
  "IV_2015": {"kappa":0.74700701,"bosque":227,"n":727,"omitidos":49,"falsos":28,"borde":227,"errorBorde":49,"errorOtros":28,"bloques":3,"puntos":[
    [17009,316156,0],[17010,315782,0],[17017,315776,0],[17018,316099,0],[17020,316131,3],[17021,316131,3],[17022,315633,0],[17022,316061,0],[17022,316107,0],[17025,316064,3],[17025,316065,3],[17026,316063,3],[17026,316064,3],[17026,316065,3],[17027,316064,3],[17028,315752,0],
    [17028,315776,0],[17028,316061,2],[17028,316064,3],[17029,316063,3],[17030,316061,3],[17033,316148,0],[17041,316070,0],[17044,315635,0],[17045,315696,0],[17060,316120,0],[17070,315701,3],[17070,315702,3],[17071,315699,3],[17071,315700,3],[17071,315701,3],[17071,315702,3],
    [17071,315703,3],[17072,315700,3],[17072,315701,3],[17072,315702,1],[17072,315703,3],[17072,315704,3],[17073,315701,3],[17073,315702,3],[17073,315703,3],[17073,315704,3],[17074,315701,3],[17074,315702,3],[17074,315703,3],[17074,315704,3],[17075,315702,3],[17075,315703,3],
    [17080,315732,0],[17081,315764,0],[17087,316090,0],[17088,315763,0],[17088,316086,0],[17180,315750,3],[17181,315750,3],[17181,315751,3],[17182,315749,3],[17193,315752,3],[17208,316073,0],[17232,316037,0],[17240,316094,3],[17240,316095,3],[17241,316094,3],[17241,316095,3],
    [17241,316096,3],[17242,316091,3],[17242,316094,3],[17242,316095,3],[17243,316092,3],[17243,316094,3],[17244,316092,3],[17261,316075,0],[17290,316086,0],[17299,316070,0],[17322,316093,0],[17328,316040,0],[17332,316100,0]
  ]},
  "III_2020": {"kappa":0.748717347,"bosque":327,"n":814,"omitidos":33,"falsos":67,"borde":249,"errorBorde":83,"errorOtros":17,"bloques":6,"puntos":[
    [15787,316621,2],[15806,315993,2],[15809,315993,2],[15814,316519,2],[15816,316461,3],[15831,315980,0],[15831,316411,0],[15836,315981,2],[15846,315946,0],[15849,316514,0],[15850,316005,2],[15854,315965,2],[15855,315964,2],[15860,316419,2],[15860,316427,2],[15870,316431,2],
    [15874,315958,0],[15876,316451,0],[15880,316467,2],[15887,316510,2],[15890,315981,0],[15890,316572,2],[15893,316419,2],[15895,316424,2],[15914,315998,2],[15914,316500,2],[15918,315927,2],[15934,316441,2],[15942,316440,2],[15942,316581,2],[15949,316503,2],[15952,316564,3],
    [15955,315983,2],[15959,316145,2],[15966,316074,2],[15971,316407,2],[15974,316035,0],[15981,316061,2],[15984,316524,2],[15987,316520,2],[16013,316168,2],[16014,316190,3],[16024,316105,2],[16025,316095,2],[16038,316125,2],[16040,316016,3],[16047,316162,2],[16058,316116,2],
    [16059,316193,2],[16060,316049,2],[16063,316019,0],[16065,316129,2],[16072,316137,0],[16077,316034,2],[16079,316137,2],[16086,316084,3],[16092,316140,2],[16101,316084,1],[16109,316166,0],[16127,316193,2],[16129,316082,3],[16135,316184,2],[16143,316177,2],[16184,316191,2],
    [16185,316173,2],[16195,316079,0],[16196,316091,2],[16198,316095,2],[16401,316290,3],[16402,316323,3],[16425,316366,3],[16425,316397,1],[16427,316290,3],[16437,316340,2],[16444,316286,3],[16444,316287,3],[16450,316232,3],[16465,316232,3],[16469,316388,3],[16473,316399,3],
    [16507,316388,3],[16518,316319,3],[16518,316345,0],[16521,316308,0],[16521,316338,3],[16530,316287,2],[16532,316363,3],[16538,316200,3],[16538,316205,3],[16542,316205,3],[16550,316216,3],[16552,316280,3],[16557,316261,0],[16569,316277,3],[16580,316200,3],[16581,316236,3],
    [16584,316312,3],[16585,316315,3],[16589,316274,3],[16596,316271,2]
  ]},
  "I_2005": {"kappa":0.75496832,"bosque":442,"n":922,"omitidos":45,"falsos":68,"borde":365,"errorBorde":66,"errorOtros":47,"bloques":11,"puntos":[
    [16800,313999,3],[16802,313992,3],[16812,313832,2],[16812,313872,3],[16820,313999,3],[16824,313993,3],[16826,313864,3],[16834,313919,3],[16835,313994,3],[16838,313834,3],[16848,313971,0],[16849,313901,1],[16851,313931,3],[16854,313803,3],[16864,313990,3],[16870,313854,3],
    [16881,313867,2],[16883,313861,3],[16883,313973,2],[16889,313834,3],[16892,313831,3],[16894,313972,0],[16902,313902,3],[16906,313799,0],[16907,313958,0],[16915,313798,0],[16918,313781,0],[16921,313996,3],[16934,313991,0],[16938,313973,0],[16954,313845,3],[16967,313944,3],
    [16978,313776,2],[16992,313774,0],[16995,313791,0],[16996,313936,0],[17000,313957,0],[17001,314063,0],[17003,314128,0],[17005,314307,2],[17012,314269,2],[17015,314001,0],[17015,314281,2],[17015,314284,2],[17017,313981,0],[17018,314321,2],[17021,313997,0],[17021,314209,3],
    [17026,314091,2],[17031,313847,0],[17038,313858,0],[17045,313848,0],[17046,313815,0],[17046,314084,3],[17047,313860,2],[17048,314067,0],[17050,314082,3],[17051,313969,0],[17052,313850,0],[17054,314071,0],[17057,313947,0],[17059,314050,0],[17062,313924,0],[17064,314239,3],
    [17072,313818,2],[17083,314388,2],[17112,313890,3],[17115,313878,0],[17117,313996,0],[17119,314305,3],[17132,314318,2],[17136,314348,2],[17141,314395,2],[17143,313904,2],[17144,313806,3],[17145,313960,0],[17145,314196,3],[17148,314338,2],[17149,313870,2],[17154,314253,3],
    [17155,313893,0],[17162,314272,0],[17175,314288,0],[17183,314368,0],[17190,314114,0],[17191,314112,0],[17194,313833,0],[17195,313883,0],[17197,313981,0],[17199,314213,3],[17226,313768,2],[17257,313796,0],[17312,314759,2],[17313,314699,3],[17314,314674,3],[17314,314756,0],
    [17316,314697,3],[17316,314713,3],[17329,313750,3],[17330,314700,3],[17332,314722,3],[17333,314699,3],[17338,314709,3],[17353,314682,3],[17458,315057,0],[17471,315069,0],[17504,314741,2],[17511,314735,3],[17511,314763,3],[17512,314755,0],[17577,315194,3],[17593,314751,0],
    [17621,313998,3]
  ]},
  "I_2010": {"kappa":0.759826075,"bosque":496,"n":991,"omitidos":47,"falsos":72,"borde":432,"errorBorde":68,"errorOtros":51,"bloques":11,"puntos":[
    [16809,313866,0],[16838,313969,3],[16843,313819,0],[16844,313968,3],[16845,313793,0],[16847,313833,0],[16848,313899,3],[16853,313819,2],[16861,313834,3],[16866,313980,3],[16871,313959,3],[16887,313814,3],[16889,313833,3],[16891,313854,3],[16891,313875,3],[16892,313852,2],
    [16892,313874,3],[16894,313830,3],[16896,313956,3],[16898,313806,3],[16906,313887,3],[16906,313997,0],[16907,313864,3],[16908,313863,3],[16909,313818,3],[16909,313923,3],[16919,313846,3],[16920,313810,0],[16930,313841,0],[16940,313831,0],[16950,313827,0],[16950,313978,0],
    [16952,313780,2],[16952,313983,0],[16956,313989,2],[16962,313867,2],[16965,313889,0],[16965,313911,2],[16980,313845,2],[16985,313966,2],[16994,313796,0],[16995,313837,0],[16998,313935,0],[17000,314097,0],[17004,314292,3],[17005,314365,3],[17009,314087,2],[17013,314366,3],
    [17026,313985,2],[17026,314051,2],[17026,314088,2],[17029,314034,2],[17032,314096,3],[17035,314132,0],[17035,314139,0],[17041,314082,2],[17044,314066,0],[17048,313812,0],[17048,314017,0],[17050,314032,0],[17053,314354,2],[17056,313865,2],[17063,314022,0],[17064,314051,0],
    [17067,313998,0],[17068,313857,2],[17086,313938,0],[17103,313889,0],[17104,313970,0],[17113,313972,0],[17113,313981,0],[17118,314387,2],[17119,313920,3],[17122,314360,2],[17133,313890,0],[17138,313945,0],[17146,314390,3],[17146,314392,2],[17151,313884,0],[17159,313878,0],
    [17165,314328,0],[17178,313789,0],[17186,314328,0],[17192,313851,3],[17192,313941,0],[17192,314169,0],[17194,314054,3],[17197,314029,0],[17198,314240,3],[17206,313794,0],[17210,314659,0],[17242,314789,0],[17277,313788,3],[17277,313789,3],[17327,314719,3],[17329,314702,3],
    [17341,314713,3],[17351,314681,3],[17365,314683,3],[17453,314763,3],[17455,314760,3],[17456,314764,3],[17457,314763,3],[17457,315001,0],[17460,315090,3],[17486,315000,0],[17488,315140,0],[17490,314769,3],[17497,315139,0],[17498,314738,2],[17511,314738,3],[17517,314798,0],
    [17518,314797,0],[17521,315055,0],[17522,315168,3],[17530,314755,3],[17590,315043,3],[17626,313913,0],[17649,313985,3]
  ]},
  "V_2010": {"kappa":0.771779287,"bosque":297,"n":766,"omitidos":23,"falsos":62,"borde":174,"errorBorde":60,"errorOtros":25,"bloques":8,"puntos":[
    [14839,317813,3],[14845,317810,3],[14913,317883,2],[15003,316686,2],[15026,316654,2],[15031,316621,3],[15034,317447,2],[15043,316659,3],[15050,316620,2],[15055,316666,3],[15060,316680,2],[15113,317415,2],[15142,317401,2],[15168,316656,2],[15200,317360,3],[15201,317360,3],
    [15205,317360,3],[15205,317369,2],[15211,317375,2],[15220,317207,3],[15250,317286,2],[15254,317214,3],[15255,317338,2],[15255,317340,2],[15309,317284,2],[15311,317526,3],[15329,317573,0],[15333,317554,3],[15334,317574,0],[15336,317341,2],[15336,317574,0],[15339,317587,2],
    [15340,317582,3],[15343,317586,2],[15349,317390,0],[15350,317572,0],[15356,317523,3],[15358,317291,0],[15373,317588,0],[15377,317251,0],[15379,317386,2],[15379,317518,0],[15389,317512,0],[15390,317487,2],[15391,317473,2],[15393,317253,0],[15394,317573,0],[15395,317556,2],
    [15399,317561,0],[15602,317077,2],[15603,316689,3],[15603,316705,0],[15609,316751,3],[15609,317042,2],[15616,316768,0],[15618,316683,2],[15618,317152,0],[15622,317129,2],[15624,316693,2],[15627,316737,0],[15637,317068,0],[15645,316745,2],[15650,316689,0],[15651,316701,2],
    [15664,316795,3],[15669,316704,2],[15669,316796,3],[15681,316794,3],[15682,317139,3],[15691,316737,2],[15696,316707,2],[15708,316777,0],[15711,317194,2],[15712,317111,0],[15723,316762,2],[15742,316738,2],[15744,317105,0],[15760,317149,3],[15764,317066,3],[15770,317074,2],
    [15773,317069,0],[15782,316787,0],[15787,316766,2],[15790,317058,0],[16009,317542,3]
  ]},
  "I_2015": {"kappa":0.776,"bosque":500,"n":1000,"omitidos":39,"falsos":73,"borde":436,"errorBorde":65,"errorOtros":47,"bloques":11,"puntos":[
    [16802,313873,3],[16804,313847,2],[16808,313872,3],[16809,313864,0],[16820,313806,2],[16827,313851,0],[16842,313817,0],[16847,313897,3],[16887,313955,0],[16889,313823,3],[16891,313779,0],[16893,313979,2],[16894,313765,2],[16895,313954,3],[16898,313943,3],[16902,313926,3],
    [16927,313862,0],[16931,313858,0],[16935,313789,0],[16936,313939,3],[16940,313827,0],[16953,313970,0],[16987,313849,3],[16987,313890,0],[16997,313861,0],[17001,313799,0],[17001,314222,2],[17001,314397,3],[17007,314365,3],[17008,314313,2],[17015,314086,3],[17022,314141,0],
    [17024,314048,2],[17031,313809,0],[17031,314350,3],[17033,314088,2],[17033,314388,0],[17034,313905,0],[17037,313989,2],[17038,314038,2],[17039,314262,3],[17043,314349,3],[17045,313930,0],[17047,314301,3],[17048,313821,0],[17061,313943,0],[17063,313866,3],[17067,314050,0],
    [17076,313869,2],[17089,314330,3],[17090,313878,2],[17091,314309,0],[17098,313907,0],[17105,314356,3],[17140,313914,2],[17140,314294,2],[17146,313915,2],[17146,314312,0],[17146,314386,3],[17147,313919,2],[17149,314333,3],[17150,314197,3],[17152,313885,0],[17154,314280,2],
    [17156,314269,0],[17157,313899,0],[17162,314039,0],[17162,314349,2],[17163,314325,0],[17167,314328,0],[17170,313986,0],[17173,314034,0],[17174,314390,3],[17178,313941,2],[17185,314147,2],[17186,313884,2],[17186,314307,2],[17186,314328,0],[17190,314159,0],[17192,313792,0],
    [17192,313885,0],[17193,314324,2],[17195,314297,2],[17198,314134,2],[17230,313791,2],[17257,313796,0],[17312,314707,3],[17312,314708,3],[17314,314679,3],[17330,314707,2],[17334,314701,3],[17334,314704,1],[17338,314696,3],[17406,315008,0],[17463,315043,0],[17469,315005,0],
    [17473,315109,0],[17475,315050,0],[17493,314768,3],[17515,314736,3],[17518,315168,3],[17522,315172,3],[17523,315171,3],[17530,314791,3],[17533,314790,3],[17539,315167,3],[17579,315130,0],[17583,315182,3],[17593,315041,3],[17617,313993,0],[17619,313946,0],[17627,313925,0]
  ]},
  "III_2000": {"kappa":0.778070523,"bosque":220,"n":659,"omitidos":14,"falsos":54,"borde":123,"errorBorde":32,"errorOtros":36,"bloques":6,"puntos":[
    [15805,316451,3],[15806,316406,0],[15807,316422,2],[15815,315980,1],[15816,315987,0],[15830,316496,2],[15849,316513,2],[15853,316497,2],[15854,316410,0],[15862,316516,2],[15867,316497,2],[15868,315978,2],[15869,316593,2],[15877,315958,0],[15884,316464,3],[15891,316593,2],
    [15896,315986,0],[15896,316435,2],[15899,315999,2],[15910,316499,2],[15912,316468,0],[15916,315997,2],[15929,315936,0],[15934,316437,0],[15938,316467,0],[15943,316475,0],[15948,315992,3],[15955,315977,3],[15961,316579,3],[15975,316555,2],[15976,315942,2],[15979,316549,2],
    [15982,316448,0],[15985,316462,1],[15986,316536,0],[15989,316529,0],[15990,316535,0],[15993,316419,2],[16073,316039,0],[16073,316040,0],[16074,316136,0],[16076,316141,0],[16085,316138,2],[16109,316007,2],[16125,316080,0],[16126,316074,0],[16128,316040,0],[16130,316085,0],
    [16136,316051,0],[16138,316040,0],[16138,316094,3],[16141,316056,2],[16143,316042,0],[16144,316061,0],[16150,316050,0],[16153,316100,3],[16195,316184,3],[16407,316338,3],[16416,316326,3],[16419,316326,3],[16446,316345,3],[16498,316324,0],[16517,316390,0],[16529,316287,0],
    [16531,316302,0],[16559,316265,0],[16593,316279,0],[16599,316219,0]
  ]},
  "VIII_2015": {"kappa":0.779551192,"bosque":233,"n":626,"omitidos":28,"falsos":37,"borde":187,"errorBorde":51,"errorOtros":14,"bloques":14,"puntos":[
    [13476,321313,3],[13591,321139,3],[13612,320638,2],[13616,320170,0],[13620,320106,2],[13622,320728,2],[13624,320113,2],[13640,320712,2],[13641,320785,3],[13643,321384,2],[13650,320088,1],[13684,320121,3],[13691,320718,3],[13696,320708,3],[13699,320136,3],[13708,320174,2],
    [13714,320768,3],[13719,320088,2],[13726,320733,3],[13728,320134,3],[13732,320179,3],[13732,321370,3],[13738,320091,3],[13756,320051,2],[13762,320135,3],[13766,320261,2],[13766,320660,3],[13772,320627,0],[13773,320035,3],[13779,320035,2],[13779,320063,0],[13785,320633,2],
    [13789,320653,2],[13792,320123,2],[13793,321374,3],[13803,319979,3],[14001,321149,2],[14001,321981,0],[14010,321105,3],[14011,321956,2],[14019,321276,2],[14024,320190,2],[14025,321316,3],[14027,321089,0],[14036,321006,1],[14043,321291,2],[14053,321010,0],[14055,321316,3],
    [14056,321309,3],[14079,321204,2],[14099,321867,0],[14105,321237,3],[14111,321182,2],[14112,321309,2],[14115,321925,0],[14116,321949,3],[14119,321930,0],[14120,320233,1],[14131,321906,0],[14144,320128,2],[14146,320111,0],[14152,320109,2],[14160,320090,2],[14184,320072,3],
    [14188,320130,2]
  ]},
  "VII_2015": {"kappa":0.781788223,"bosque":315,"n":793,"omitidos":40,"falsos":43,"borde":217,"errorBorde":61,"errorOtros":22,"bloques":15,"puntos":[
    [14095,319224,2],[14150,319223,0],[14174,319216,2],[14179,319544,1],[14412,319832,3],[14469,319801,3],[14550,318670,2],[14606,319114,0],[14619,319179,3],[14640,318523,3],[14645,318513,3],[14652,318417,3],[14654,319013,3],[14659,319096,3],[14660,319098,3],[14664,319163,3],
    [14665,318486,3],[14666,319131,3],[14667,319146,3],[14690,319129,3],[14706,319036,2],[14720,319158,3],[14727,319068,2],[14733,318506,3],[14755,319165,3],[14770,319125,1],[14791,318509,2],[14806,319780,0],[14818,318311,2],[14828,318315,2],[14828,318348,3],[14835,318387,3],
    [14872,318324,3],[14878,318236,0],[14885,318230,2],[14888,318272,0],[14897,318278,0],[14899,318278,2],[14912,318358,0],[14931,318217,2],[14947,318320,0],[14985,318256,2],[15006,318615,3],[15007,318782,0],[15021,318525,2],[15029,318412,3],[15029,318538,2],[15037,318566,1],
    [15041,318439,1],[15043,318541,3],[15080,318528,0],[15086,318531,0],[15102,318666,3],[15105,318799,0],[15108,318471,3],[15118,318459,2],[15125,318472,2],[15127,318782,2],[15133,318518,2],[15144,318772,2],[15147,318486,3],[15148,318425,3],[15169,318636,3],[15176,318798,0],
    [15180,318628,0],[15188,318748,0],[15192,318771,0],[15193,318600,3],[15198,318691,2],[15231,318241,3],[15258,318319,3],[15272,318254,3],[15364,318275,3],[15404,318435,0],[15406,318411,2],[15411,318495,3],[15413,318424,2],[15417,318523,3],[15419,318520,2],[15436,318436,2],
    [15456,318339,2],[15499,318391,0],[15511,318579,3]
  ]},
  "VIII_2010": {"kappa":0.787172045,"bosque":388,"n":842,"omitidos":46,"falsos":43,"borde":237,"errorBorde":71,"errorOtros":18,"bloques":17,"puntos":[
    [13181,321596,1],[13240,321216,2],[13278,321343,1],[13306,321227,2],[13399,321278,0],[13411,321372,2],[13432,321261,2],[13435,321366,3],[13462,321331,2],[13483,321296,2],[13492,321141,2],[13517,321351,3],[13591,321252,0],[13591,321333,0],[13598,321398,3],[13608,320042,3],
    [13615,320099,2],[13621,320027,2],[13625,320100,2],[13625,320103,2],[13630,320057,3],[13631,320699,3],[13632,320741,2],[13632,321296,0],[13641,320079,3],[13644,320642,2],[13646,320085,2],[13651,321262,2],[13652,321375,1],[13653,321383,1],[13655,320058,3],[13657,320602,3],
    [13676,320168,2],[13679,320739,2],[13692,320081,3],[13698,320094,3],[13701,320143,3],[13701,320721,1],[13703,320750,0],[13704,320209,2],[13707,321388,2],[13713,320240,2],[13713,320639,3],[13714,320609,3],[13716,320196,3],[13740,320130,3],[13740,320165,2],[13750,320135,3],
    [13754,320113,3],[13755,320789,3],[13776,321230,1],[13784,320646,2],[13787,320022,2],[13790,320011,3],[13797,320684,2],[13798,321285,2],[13907,319988,2],[14012,321898,3],[14013,321113,3],[14013,321956,3],[14019,321099,1],[14020,320212,3],[14021,321111,3],[14042,320215,2],
    [14048,321971,2],[14049,321931,2],[14056,321154,2],[14062,321805,1],[14065,321843,2],[14065,321898,0],[14074,321312,3],[14104,321048,3],[14105,320175,3],[14107,320134,0],[14125,320006,2],[14127,320038,2],[14140,321269,3],[14143,321189,3],[14151,320112,2],[14155,321097,3],
    [14155,321125,3],[14157,321366,3],[14164,321232,3],[14172,320041,2],[14187,320129,0],[14191,320071,3],[14195,320106,3],[14401,321756,1],[14402,321789,1]
  ]},
  "VII_2010": {"kappa":0.797254882,"bosque":265,"n":733,"omitidos":31,"falsos":38,"borde":188,"errorBorde":46,"errorOtros":23,"bloques":18,"puntos":[
    [13981,319191,2],[14022,319236,3],[14099,319252,0],[14423,319841,3],[14439,318665,3],[14457,319822,3],[14461,318616,3],[14483,318645,0],[14572,318796,2],[14580,318113,2],[14599,318765,2],[14623,318401,3],[14641,318499,3],[14649,319194,2],[14687,319043,0],[14702,319102,2],
    [14707,319037,2],[14710,319070,0],[14710,319140,2],[14726,319026,3],[14743,319000,2],[14747,319009,2],[14751,319147,3],[14780,319072,0],[14787,318505,3],[14788,318509,3],[14821,319732,3],[14832,319658,3],[14833,318272,0],[14836,318216,2],[14843,319669,3],[14845,319656,3],
    [14847,318375,0],[14856,318207,2],[14863,318286,3],[14882,318306,2],[14890,317981,0],[14904,318279,0],[14908,318367,0],[14913,319660,3],[14917,318290,0],[14924,318364,3],[14926,318286,0],[15025,318467,0],[15037,318565,3],[15040,318561,0],[15058,318568,2],[15089,318496,0],
    [15094,318702,0],[15103,318713,0],[15103,318727,2],[15116,318509,2],[15123,318410,3],[15144,318684,3],[15147,318484,1],[15147,318556,1],[15157,318586,2],[15158,318690,3],[15165,318532,0],[15184,318713,0],[15186,318631,3],[15198,318569,0],[15219,318251,3],[15234,318242,3],
    [15254,318337,3],[15298,318310,3],[15308,318311,3],[15459,318329,3],[15543,318530,0]
  ]},
  "III_2010": {"kappa":0.805984626,"bosque":409,"n":844,"omitidos":24,"falsos":58,"borde":218,"errorBorde":64,"errorOtros":18,"bloques":9,"puntos":[
    [15710,316630,2],[15711,316606,2],[15719,316620,3],[15734,316604,0],[15752,316617,3],[15802,316529,3],[15804,316520,0],[15808,315980,2],[15810,316503,2],[15816,316491,2],[15822,316525,2],[15824,316427,2],[15828,316415,2],[15838,316421,0],[15839,316012,3],[15844,316560,0],
    [15845,316531,2],[15853,316439,0],[15857,316002,3],[15858,316430,3],[15859,316419,2],[15867,316498,2],[15875,316007,2],[15887,315990,0],[15891,316426,2],[15894,315983,2],[15896,316475,3],[15899,316440,2],[15902,316464,3],[15907,316496,2],[15907,316504,2],[15912,316466,0],
    [15913,316506,0],[15914,316483,3],[15915,316000,0],[15916,316439,2],[15925,316464,0],[15927,316011,2],[15938,316452,2],[15945,316471,0],[15958,315915,2],[15958,316457,3],[15959,316400,0],[15966,316111,2],[15967,315956,0],[15973,315916,2],[15978,316437,2],[15979,315942,2],
    [15980,316573,2],[15985,316408,2],[15985,316516,2],[15987,316121,2],[15991,316593,2],[15992,316121,2],[15997,316576,2],[15998,316576,2],[16057,316043,3],[16075,316152,2],[16077,316013,2],[16077,316090,3],[16078,316064,3],[16080,316090,3],[16099,316139,2],[16100,316091,3],
    [16102,316051,2],[16102,316105,3],[16117,316046,0],[16124,316149,3],[16137,316053,2],[16139,316094,3],[16146,316038,0],[16156,316058,2],[16184,316046,3],[16194,316022,2],[16198,316111,0],[16432,316348,3],[16485,316350,3],[16537,316268,0],[16564,316248,0],[16564,316262,3],
    [16587,316302,3],[16594,316237,3]
  ]},
  "III_2015": {"kappa":0.841539731,"bosque":453,"n":945,"omitidos":18,"falsos":57,"borde":196,"errorBorde":51,"errorOtros":24,"bloques":7,"puntos":[
    [15108,316604,3],[15721,316617,2],[15780,316604,1],[15812,316411,2],[15812,316489,0],[15827,316420,2],[15832,316005,3],[15837,316413,2],[15844,315965,0],[15873,316591,0],[15877,316408,2],[15877,316589,2],[15880,316015,2],[15882,316504,2],[15888,316537,0],[15889,316535,2],
    [15891,316419,2],[15892,316003,0],[15902,316558,3],[15906,316508,2],[15907,315932,2],[15907,315933,2],[15908,316500,2],[15909,316505,0],[15920,315993,2],[15920,316460,2],[15920,316534,2],[15922,316015,2],[15923,316449,2],[15923,316499,0],[15930,316037,2],[15934,316443,2],
    [15946,316504,2],[15957,316460,3],[15959,316143,2],[15964,316110,2],[15965,316052,0],[15969,316077,2],[15969,316079,0],[15971,316404,1],[15972,316407,3],[15974,316076,0],[15980,316572,2],[15989,315939,2],[15993,316525,3],[15999,316430,2],[16013,316158,3],[16021,316098,2],
    [16028,316188,2],[16032,316053,3],[16046,316157,0],[16054,316126,0],[16064,316159,0],[16069,316138,2],[16077,316068,3],[16084,316091,0],[16100,316086,3],[16102,316057,2],[16109,316032,2],[16130,316010,2],[16130,316046,0],[16140,316003,3],[16142,316044,0],[16143,316021,0],
    [16146,316045,0],[16152,316101,3],[16156,316165,3],[16164,316182,2],[16194,316120,3],[16198,316065,0],[16400,316330,3],[16401,316268,3],[16468,316214,0],[16533,316280,0],[16595,316226,0]
  ]},
  "III_2005": {"kappa":0.841568724,"bosque":213,"n":603,"omitidos":8,"falsos":37,"borde":92,"errorBorde":20,"errorOtros":25,"bloques":6,"puntos":[
    [15805,315983,0],[15810,316409,0],[15814,315972,0],[15815,316413,0],[15831,315982,0],[15850,316414,2],[15854,316419,2],[15855,315967,3],[15857,316412,0],[15873,315964,2],[15885,316551,0],[15889,316421,2],[15894,316431,0],[15896,315985,0],[15905,316443,0],[15949,316484,2],
    [15952,315991,2],[15970,316054,2],[15977,316431,0],[15982,315945,0],[15984,316405,3],[15989,316525,2],[15990,316541,2],[15997,316066,2],[16032,316085,3],[16048,316133,3],[16052,316110,3],[16058,316004,2],[16068,316159,0],[16071,316033,0],[16071,316034,0],[16074,316039,0],
    [16095,316140,0],[16120,316035,0],[16124,316044,0],[16136,316076,0],[16146,316057,0],[16157,316162,2],[16193,316187,0],[16199,316093,0],[16438,316338,3],[16438,316339,3],[16440,316340,3],[16533,316266,0],[16537,316254,0]
  ]},
  "VI_2010": {"kappa":0.887760404,"bosque":307,"n":792,"omitidos":25,"falsos":17,"borde":99,"errorBorde":33,"errorOtros":9,"bloques":10,"puntos":[
    [17523,319729,3],[17546,319724,3],[17548,319725,3],[17553,319710,3],[17555,319717,3],[17556,319693,3],[17559,319618,0],[17562,319692,3],[17569,319610,0],[17569,319619,0],[17577,319670,3],[17583,319799,3],[17589,320057,3],[17591,319674,2],[17591,319754,3],[17593,319617,3],
    [17598,319687,1],[18003,319099,2],[18026,319041,2],[18031,319030,0],[18048,319035,3],[18053,318099,2],[18054,319027,3],[18067,318117,0],[18070,319011,3],[18093,318079,0],[18134,318033,1],[18181,319016,2],[18182,318394,2],[18183,318036,2],[18216,317971,3],[18235,317996,2],
    [18249,317821,0],[18270,317914,2],[18274,317873,3],[18277,317838,3],[18282,317835,3],[18282,317948,2],[18283,317834,3],[18285,317870,3],[18533,317988,3],[18548,317989,3]
  ]},
  "IV_2005": {"kappa":0.894944872,"bosque":108,"n":606,"omitidos":0,"falsos":20,"borde":103,"errorBorde":2,"errorOtros":18,"bloques":3,"puntos":[
    [17010,315761,0],[17062,316003,0],[17125,315781,0],[17156,315747,0],[17188,316183,0],[17232,316038,0],[17264,316119,0],[17283,316081,0],[17289,316084,0],[17292,316071,0],[17303,316083,0],[17308,316067,0],[17311,316182,0],[17313,316080,0],[17314,316188,0],[17317,316089,0],
    [17325,316029,2],[17327,316050,2],[17334,316084,0],[17337,316090,0]
  ]},
  "IV_2000": {"kappa":0.939502708,"bosque":118,"n":618,"omitidos":0,"falsos":12,"borde":103,"errorBorde":0,"errorOtros":12,"bloques":4,"puntos":[
    [16599,316369,0],[17121,315795,0],[17231,316038,0],[17239,316068,0],[17301,316073,0],[17312,316080,0],[17315,316086,0],[17327,316084,0],[17332,316110,0],[17335,316101,0],[17336,316110,0],[17337,316103,0]
  ]}
};

if (EJECUCION === 'lote') registerExports(LOTE);
else {
  showWelcome();
  verifyAssets();
}
