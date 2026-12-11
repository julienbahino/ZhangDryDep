"""Monthly ERA5 downloads for ZhangDryDep V0.4; run on authenticated computer."""
import argparse, calendar, json, zipfile, time, logging
from pathlib import Path
VARIABLES = ['2m_temperature','2m_dewpoint_temperature','surface_pressure','friction_velocity','surface_sensible_heat_flux','surface_solar_radiation_downwards','total_sky_direct_solar_radiation_at_surface','total_precipitation','skin_reservoir_content','skin_temperature','leaf_area_index_high_vegetation','leaf_area_index_low_vegetation','high_vegetation_cover','low_vegetation_cover']
AREA=[6.25,-5.0,6.25,-5.0]
def request(y,m):
    return dict(product_type=['reanalysis'],variable=VARIABLES,year=[str(y)],month=[f'{m:02}'],day=[f'{d:02}' for d in range(1,calendar.monthrange(y,m)[1]+1)],time=[f'{h:02}:00' for h in range(24)],area=AREA,data_format='netcdf',download_format='zip')
def valid(p):
    try:
        with zipfile.ZipFile(p) as z:
            return any(n.endswith('.nc') for n in z.namelist()) and z.testzip() is None
    except (OSError,zipfile.BadZipFile): return False
def main():
    p=argparse.ArgumentParser(); p.add_argument('--start',default='2002-01'); p.add_argument('--end',default='2007-12'); p.add_argument('--output',default='ERA5_Lamto'); p.add_argument('--dry-run',action='store_true'); a=p.parse_args()
    months=[(y,m) for y in range(2002,2008) for m in range(1,13) if a.start<=f'{y}-{m:02}'<=a.end]
    if not months: p.error('No months selected in 2002–2007')
    if a.dry_run:
        print(json.dumps([request(y,m) for y,m in months],indent=2)); return
    import cdsapi
    root=Path(a.output); root.mkdir(parents=True,exist_ok=True)
    logging.basicConfig(level=logging.INFO,format='%(asctime)s %(message)s',handlers=[logging.StreamHandler(),logging.FileHandler(root/'download.log',encoding='utf-8')])
    client=cdsapi.Client()
    for i,(y,m) in enumerate(months,1):
        stem=f'Lamto_{y}_{m:02}'; target=root/(stem+'.zip'); tmp=root/(stem+'.part'); req=request(y,m)
        (root/(stem+'.json')).write_text(json.dumps(req,indent=2),encoding='utf-8')
        if valid(target): logging.info('%s/%s %s already downloaded',i,len(months),stem); continue
        for attempt in range(3):
            try:
                tmp.unlink(missing_ok=True); logging.info('%s/%s requesting %s',i,len(months),stem)
                client.retrieve('reanalysis-era5-single-levels',req,str(tmp))
                if not valid(tmp): raise ValueError('Invalid ZIP or missing NetCDF')
                tmp.replace(target); logging.info('Saved %s',target); break
            except Exception:
                logging.exception('Request failed')
                if attempt==2: raise
                time.sleep(300*(attempt+1))
    logging.info('All selected months downloaded; scientific data validation still required.')
if __name__=='__main__': main()
