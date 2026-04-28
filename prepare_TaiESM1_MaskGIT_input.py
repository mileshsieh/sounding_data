from glob import glob
import numpy as np
import pandas as pd
from scipy.interpolate import griddata
import xarray as xr
import sndUtils as su

def uv2ws(ser):
    return np.sqrt(ser.U**2 + ser.V**2)

def uv2wd(ser):
    if ser.U==0:
        if ser.V>0:
            return 180.0
        else:
            return 0.0
    else:
        return 180.0 + np.arctan2(ser.U, ser.V) * 180.0 / np.pi

LVD_DIR='/data/mileshsieh/future_pollution_weather_in_Taiwan'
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
    ztop=5000
    hgt=np.array([46.551724137931, 160.344827586207, 301.724137931034, 
                  470.689655172414, 667.241379310345, 891.379310344828, 1143.10344827586, 
                  1422.41379310345, 1729.31034482759, 2063.79310344828, 2425.86206896552, 
                  2815.51724137931, 3232.75862068965, 3677.58620689655, 4150])
    output=[]
    for i,dd in enumerate(df.yyyymmdd.values):
        print(dd)
        snd=pd.read_csv('./ish_TaiESM1_snd/%s.csv'%dd,header=0)
        # Use the vertical interpolation function
        vip = su.vertical_interpolate_by_height(snd['HGHT'], snd['PRES'], hgt, PRES=True)
        vit = su.vertical_interpolate_by_height(snd['HGHT'], snd['TEMP'], hgt)
        viqv = su.vertical_interpolate_by_height(snd['HGHT'], snd['qv'], hgt)
        viu = su.vertical_interpolate_by_height(snd['HGHT'], snd['U'], hgt)
        viv = su.vertical_interpolate_by_height(snd['HGHT'], snd['V'], hgt)
        vi_snd=pd.DataFrame({'HGHT':hgt,'PRES':vip,'TEMP':vit,'qv':viqv,'U':viu,'V':viv})
        #su.plot_comp(snd,vi_snd,vi_snd,ztop,pd.to_datetime(df.date[i]),'ishigaki')
        vi_snd['WS']=vi_snd.apply(uv2ws,axis=1)
        vi_snd['WD']=vi_snd.apply(uv2wd,axis=1)
        output.append(np.concatenate([vi_snd.WS.values,vi_snd.WD.values]))
    output=np.array(output,dtype=np.float32)
    print(df.date.size,output.shape)
    np.save('./input_MaskGIT.LVD.%s_%s_%04d0101-%04d1231.npy'%(m,'SSP-585',run,run+9),output)
    df[['date','yyyymmdd']].to_csv('./caselist_MaskGIT.LVD.%s_%s_%04d0101-%04d1231.csv'%(m,'SSP-585',run,run+9),index=False)
