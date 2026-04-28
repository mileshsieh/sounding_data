from glob import glob
import numpy as np
import pandas as pd
from scipy.interpolate import griddata
import xarray as xr

LVD_DIR='/data/mileshsieh/future_pollution_weather_in_Taiwan'
dataDir='/data/mileshsieh/CMIP6/'
template='%s/%s/%s/atmos/day/r1i1p1f1/%s_day_%s_%s_r1i1p1f1_gn_%04d0101-*.nc'
[min_lon_ish, max_lon_ish, min_lat_ish, max_lat_ish]=[122,126,22,26]

def as_cftime(date_str: str, calendar: str):
    # 用 xr.cftime_range 產生單一 cftime 物件（保證 calendar 一致）
    return xr.cftime_range(start=date_str, periods=1, calendar=calendar)[0]

ishigaki={'lat':24.33,'lon':124.16}

if __name__=='__main__':
    #load historical/ssp-585 upstream flow regimes and local flows
    m='TaiESM1'
    sce='ssp585'
    run=2091
    df=pd.read_csv('%s/data/LVD.%s_%s_%04d0101-%04d1231.csv'%\
               (LVD_DIR,m,'SSP-585',run,run+9),header=0)
    nday=df.date.size
    print(run,nday)
    dateDict={2085:df[df.date<'2095-01-01'].date.values,
              2095:df[df.date>='2095-01-01'].date.values}

    plevs=np.array([1000.,  850.,  700.,  500.,  250.,  100.,   50.,   10.])
    varList=['zg','ta','hus','ua','va',]
    final=[]
    for yr_start in dateDict.keys():
        #open multiple files
        fList=[glob(template%(dataDir,m,sce,var,m,sce,yr_start))[0] for var in varList]
        #print(len(fList),fList)
        #open multiple files
        ds=xr.open_mfdataset(fList).sel(lat=slice(min_lat_ish,max_lat_ish),lon=slice(min_lon_ish,max_lon_ish))
        cal = ds['time'].dt.calendar 
        targets = [as_cftime(dd, cal) for dd in dateDict[yr_start]]
        ds=ds.sel(time=targets, method='nearest')
        print(ds.time.size)
        #ish_nearest=ds.sel(lat=ishigaki['lat'],lon=ishigaki['lon'],method='nearest')
        ish_interp=ds.interp(lat=ishigaki['lat'],lon=ishigaki['lon'])
        hght2D=ish_interp['zg'].values
        temp2D=ish_interp['ta'].values-273.15
        qv2D=ish_interp['hus'].values*1e3
        U2D=ish_interp['ua'].values
        V2D=ish_interp['va'].values
        for i,dd in enumerate(dateDict[yr_start]):
            print(i,dd)
            snd=pd.DataFrame({'PRES':plevs,'HGHT':hght2D[i,:],'TEMP':temp2D[i,:],\
                              'qv':qv2D[i,:],'U':U2D[i,:],'V':V2D[i,:]})
            snd.to_csv('./ish_TaiESM1_snd/%s.csv'%pd.to_datetime(dd).strftime('%Y%m%d'),index=False)
        
