# -*- coding: utf-8 -*-
"""
Created on Sun Mar  4 14:22:14 2018

@author: miles
utility for sounding to initial condition of VVM
"""
import pandas as pd
import requests,io,os,re,glob
import numpy as np
import xarray as xr
from scipy import interpolate
#from skewt import SkewT
from datetime import datetime
import matplotlib.pyplot as plt
import matplotlib
matplotlib.rc('xtick',labelsize=10)
matplotlib.rc('ytick',labelsize=10)

Lv=2.5e6
Cp=1004.0

def calcTHTA(ser):
  return (ser.TEMP+273.15)*np.power(1000/ser.PRES,287/1004.0)

def calcTHTE(ser):
  return ser.THTA+Lv*ser.qv/1000.0/Cp

def md2u(ser):
  rdir = (270.-ser.DRCT)*(np.pi/180.)
  return ser.SKNT/1.944*np.cos(rdir)
  
def md2v(ser):
  rdir = (270.-ser.DRCT)*(np.pi/180.)
  return ser.SKNT/1.944*np.sin(rdir)

def calcEs(temp):
  #return 6.11*np.exp(temp*17.27/(temp+237.3))
  return 6.11*np.exp(19.85-(5418.7/(temp+273.15)))
    
def calcTd(ser):
  es=calcEs(ser.TEMP)
  e=ser.RELH*es/100.0
  td=(237.3*np.log(e/6.11))/(17.27-np.log(e/6.11))
  if td>ser.TEMP:
    td=ser.TEMP
  return td
def calcQ(ser):
  rv=ser.MIXR/1000.0
  return rv/(1.0+rv)*1000.0

def calcMixR(ser):
  es=calcEs(ser.TEMP)
  e=ser.RELH*es/100.0
  return 0.622*e/(ser.PRES-e)*1000.0

def getSnd(workingDir,stn,stime):
    if stn=='46692':
        [snd,lfc,lcl]=_getCwbSnd_ASRAD(workingDir,stn,stime)
    elif stn=='47918':
        [snd,lfc,lcl]=_getIshSnd(workingDir,stn,stime)
        if snd is None:
            [snd,lfc,lcl]=_getSndOnWeb(workingDir,stn,stime)
    return [snd,lfc,lcl]

def _getIshSnd(workingDir,stn,stime):
    fname='./ishigaki_sounding/47918.%s_00.csv'%stime.strftime('%Y%m%d')
    print(fname)
    try:
        snd=pd.read_csv(fname,header=0,index_col=0,na_values=['','999.0','999.9'])
    except:
        return [None,None,None]
    print(stime.strftime('%Y%m%d'),snd.HGHT.values[0],snd.HGHT.values[-1])
    return [snd[['HGHT','PRES','TEMP','qv','U','V']],None,None]
    
def _getCwbSnd_ASRAD(workingDir,stn,stime):
    fname='./cwb_sounding_ASRAD/data/%s.%s00.csv'%(stn,stime.strftime('%Y%m%d'))
    print(fname)
    try:
        snd=pd.read_csv(fname,na_values=['999.0','999.9'])
    except:
        return [None,None,None]
    lower=snd[snd.HGHT<6000].copy()
    lower=lower.dropna(subset=['TEMP','RELH'],how='any')
    upper=snd[snd.HGHT>=6000].copy()
    upper=upper.dropna(subset=['TEMP'])
    upper.fillna({'RELH':0.0},inplace=True)
    a=pd.concat([lower,upper])
    a.dropna(subset=['DRCT','WS'],inplace=True)
    a['SKNT']=a.apply(lambda ser:ser.WS*1.944,axis=1)
    a['U']=a.apply(md2u,axis=1)
    a['V']=a.apply(md2v,axis=1)
    a['MIXR']=a.apply(calcMixR,axis=1)
    a['qv']=a.apply(calcQ,axis=1)     

    a.to_csv(workingDir+'sounding_data/%s.%s_%s.csv'%(stn,stime.strftime('%Y%m%d'),'00'),index=False)
    print(stime.strftime('%Y%m%d'),snd.HGHT.values[0],snd.HGHT.values[-1])
    return [a[['HGHT','PRES','TEMP','qv','U','V']],None,None]

def _getSndOnWeb(workingDir,stn,stime):
    url = 'http://weather.uwyo.edu/cgi-bin/sounding'
    sounding_col=['PRES','HGHT','TEMP','DWPT','RELH','MIXR','DRCT','SKNT','THTA','THTE','THTV']
    # Prepare the data
    parm={'region':'seasia',
          'TYPE':'TEXT:LIST',
          }
    #疊代所有的氣象站跟所有的日期
    #改變站號跟日期的設定
    #送出去抓資料
    parm['YEAR']='%04d'%stime.year
    parm['MONTH']='%02d'%stime.month 
    parm['FROM']='%02d00'%stime.day
    parm['TO']='%02d00'%stime.day
    parm['STNM']=stn    
    
    r = requests.post(url, data = parm)
    lines=r.text.splitlines()
    if 'Can' in lines[1]:
        print(lines[1])
        return [None,None,None]
    elif len(lines)<35:
        print('Empty webpage returned')
        return [None,None,None]
    sounding_text=''
    LFC=None
    LCL=None
    pat=r'(\s+\d*\.\d+)'  
    for line in lines:
        #print(len(line))
        if len(line)==77:
            #print(line)
            sounding_text+=line+'\n\r'
        elif re.search(r'Level of Free Convection',line)!=None:
            #print(line)
            print('LFC',re.search(pat,line).group()) 
            LFC=float(re.search(pat,line).group())
        elif re.search(r'Pres \[hPa\] of the Lifted Condensation Level',line)!=None:
            #print(line)
            print('LCL',re.search(pat,line).group()) 
            LCL=float(re.search(pat,line).group())
                             
    a=pd.read_fwf(io.StringIO(sounding_text),names=sounding_col,skiprows=4,\
                  colspecs=[(0,7),(8,15),(16,23),(24,31),(31,36),(37,44),(45,50),(52,57),(59,64),(65,71),(73,78)])
    #print(a.head(20))
    #a=a.dropna(how='all')

    a['U']=a.apply(md2u,axis=1)
    a['V']=a.apply(md2v,axis=1)
    a['qv']=a.apply(calcQ,axis=1)     

    a.to_csv('./ishigaki_sounding/%s.%s_%s.csv'%(parm['STNM'],stime.strftime('%Y%m%d'),'00'))
    print(stime.strftime('%Y%m%d'),a.HGHT.values[0],a.HGHT.values[-1])
    return [a[['HGHT','PRES','TEMP','qv','U','V']],LFC,LCL]

def snd2ini(workingDir,a,stnName,stime,lbl=None):
    dateStr=stime.strftime('%Y%m%d')
    varList=['U','V','TEMP','qv','PRES']
    snd=a.ffill()
    ini_data={}
    for var in varList:
        if var=='TEMP':
            ini_data[var]=snd['TEMP'].values+273.15
        else:
            ini_data[var]=snd[var].values
    if lbl is not None:  
        OUT = open(f'{workingDir}ini_data/{stnName}_{dateStr}_{lbl}.txt','w')
    else:
        OUT = open(f'{workingDir}ini_data/{stnName}_{dateStr}.txt','w')
    [OUT.write('  %8s '%s) for s in ['P[hPa]','T[K]','Qv[g/kg]','U[m/s]','V[m/s]']]
    OUT.write('\n')
    for k in range(ini_data['PRES'].shape[0]):
        arr=np.array([ini_data[var][k] for var in ['PRES','TEMP','qv','U','V']])
        OUT.write(' %9.4f   %8.4f   %8.4f   %8.4f   %8.4f\n'%tuple(arr))
    OUT.close()
    
    return ini_data

def plotSndComp(workingDir,stnList,stime,ini_data_list,levs,ztop):
    
    pltConfig={
            'TEMP':['Temperature (degC)',-130.0,40.0],
            'qv':['$q_v$ (g/kg)',-0.5,25.0],
            'U':['U(m/s)',-20.0,75.0],
            'V':['V(m/s)',-20.0,75.0],
            }
    varList=['TEMP','qv','U','V']
    #plot
    ymin=0
    ymax=ztop
    yint=1000
    ntick=(ymax-ymin)//yint+1
    plt.close()
    fig=plt.figure(figsize=(20,10))
    ax1 = fig.add_axes([0.08,0.1,0.2,0.8])
    ax2 = fig.add_axes([0.31,0.1,0.2,0.8],sharey=ax1)
    ax3 = fig.add_axes([0.54,0.1,0.2,0.8],sharey=ax1)
    ax4 = fig.add_axes([0.77,0.1,0.2,0.8],sharey=ax1)
    
    for ax,var in zip([ax1,ax2,ax3,ax4],varList):
        if var=='TEMP':
            ax.plot(ini_data_list[0][var][levs]-273.15,levs,'b',label=stnList[0])
            ax.plot(ini_data_list[1][var][levs]-273.15,levs,'r',label=stnList[1])
        else:
            ax.plot(ini_data_list[0][var][levs],levs,'b',label=stnList[0])
            ax.plot(ini_data_list[1][var][levs],levs,'r',label=stnList[1])
            
        ax.set_yticks([(i+1)*yint for i in range(ntick)])
        ax.set_ylim((ymin,ymax))
        ax.set_ylabel('Height(m)',fontsize=15)
        ax.set_xlabel(pltConfig[var][0],fontsize=30)
        #ax.set_xlim((pltConfig[var][1],pltConfig[var][2]))
        ax.grid(True)
    
    ax1.legend(loc=2,fontsize=16)
    plt.suptitle(stime.strftime('%Y%m%d')+'_00z',fontsize=45)
    plt.savefig(workingDir+'ini_figure/%s.%s_%s.png'%('comp',stime.strftime('%Y%m%d'),'00'))

def plotSnd(workingDir,stn,stime,snd,title,ztop,thta=False):
    #plot
    ymin=0.0
    ymax=ztop/1000.0
    yint=1.0
    ntick=int((ymax-ymin)//yint)+1
    plt.close()
    fig=plt.figure(figsize=(20,10))
    #ax1 = plt.subplot(131)
    ax1 = fig.add_axes([0.08,0.1,0.2,0.8])
    if thta:
        ax1.plot(snd.THTA,snd.HGHT/1000.0,'r-',lw=3,label='$\\theta$')
        ax1.plot(snd.THTE,snd.HGHT/1000.0,'g--',lw=3,label='$\\theta_v$')
        plt.xlabel('K',fontsize=30)
        plt.legend(loc=2,fontsize=20)
        ax1.set_xlim((280.0,320.0))
    else:
        ax1.plot(snd.TEMP+273.15,snd.HGHT/1000.0,'k--',lw=3)
        plt.xlabel('Temperature (K)',fontsize=30)
        plt.axvline(173., color='r')
        #ax1.set_xlim((0.0,30.0))
    ax1.set_yticks([(i+1)*yint for i in range(ntick)])
    ax1.set_ylim((ymin,ymax))
    plt.ylabel('Height(km)',fontsize=30)
    ax1.grid(True)
    
    #ax2 = plt.subplot(132)
    ax2 = fig.add_axes([0.31,0.1,0.2,0.8],sharey=ax1)
    ax2.set_yticks([(i+1)*yint for i in range(ntick)])
    ax2.set_ylim((ymin,ymax))
    ax2.plot(snd.qv,snd.HGHT/1000.0,'r--',lw=3)
    plt.xlabel('$q_v$ (g/kg)',fontsize=30)
    #plt.ylabel('Height(km)',fontsize=30)
    ax2.set_xlim((-0.5,25.0))
    ax2.grid(True)
    #plt.title('Water vapor',fontsize=15)
    
    #U and V
    #ax3 = plt.subplot(133)
    ax3 = fig.add_axes([0.54,0.1,0.2,0.8],sharey=ax1)
    ax3.set_yticks([i*yint for i in range(ntick)])
    ax3.set_ylim((ymin,ymax))
    ax3.plot(snd.U,snd.HGHT/1000.0,'r-',lw=3,label='U')
    ax3.plot(snd.V,snd.HGHT/1000.0,'b-',lw=3,label='V')
    #plt.ylabel('Height(m)',fontsize=15)
    plt.xlabel('m/s',fontsize=15)
    ax3.set_xlim((-20.0,20.0))
    ax3.grid(True)
    plt.legend(fontsize=20)

    # Windbarb  
    ax4 = fig.add_axes([0.77,0.1,0.2,0.8],sharey=ax1)
    ax4.set_yticks([i*yint for i in range(ntick)])
    ax4.set_ylim((ymin,ymax))
    #ax4.set_xlim((-1,1))
    plt.axvline(x=0,lw=2,color='k')
    nbarb=snd.HGHT[snd.HGHT<=ztop].size
    plt.barbs([0.0]*nbarb,snd.HGHT.values[:nbarb]/1000.0,\
               snd.U.values[:nbarb]*1.944,snd.V.values[:nbarb]*1.944,\
               lw=1,color='red')
    ax4.grid(True)
  
    plt.suptitle(stime.strftime('%Y%m%d')+'_00z    site=%s'%stn,fontsize=45)
    plt.savefig(workingDir+'ini_figure/%s.png'%title)

def draw_skewt(snd,stno,tmStr,figname):
    mydata=dict(zip(('hght','pres','temp','dwpt','sknt','drct'),\
      (snd.HGHT.values,snd.PRES.values,snd.TEMP.values,\
      snd.DEWT.values,snd.SKNT.values,snd.DRCT.values)))
    S=SkewT.Sounding(soundingdata=mydata)
    S['StationNumber']=stno
    S['SoundingDate']=tmStr
    plt.close()
    S.plot_skewt(parcel_type='surface',imagename=figname)
    return

def vertical_interpolate_by_height(vcoord_data, interp_var, interp_levels, PRES=False):
    # Use numpy to interpolate from observed levels to grid levels
    # interpolate log(P) by height
    if PRES:
        logp=np.log(interp_var)
        model = interpolate.interp1d(vcoord_data, logp, fill_value="extrapolate")
        interp_data = model(interp_levels)
        interp_data = np.exp(interp_data)
    else:
        model = interpolate.interp1d(vcoord_data, interp_var, fill_value="extrapolate")
        interp_data = model(interp_levels)

    # Mask for missing data (generally only near the surface)
    mask_low = interp_levels > vcoord_data.iloc[-1]
    mask_high = interp_levels < vcoord_data.iloc[0]
    interp_data[mask_low] = interp_var.iloc[-1]
    interp_data[mask_high] = interp_var.iloc[0]
    return interp_data

def get_ERA5_sounding(stime,lon,lat):
    #ERA5
    ERA5_PRS_DIR='/data/dadm1/reanalysis/ERA5/PRS/day'
    yrstr=f'{stime.year}'
    yrmonstr=f'{stime.year}{stime.month:02}'
    fList=np.concatenate([np.array(sorted(glob.glob('%s/%s/%s/ERA5_PRS_%s_%s_r1440x721_day.nc'%\
                          (ERA5_PRS_DIR,var,yrstr,var,yrmonstr)))) for var in ['z','t','q','u','v']])
    #print(lon,lat,fList)
    ds_ERA5=xr.open_mfdataset(fList).sel(time=stime.strftime('%Y-%m-%d'),\
            longitude=124.16,latitude=24.33,method='nearest').squeeze()
            #longitude=124.0,latitude=24.5,method='nearest').squeeze()
    #in case the data is missing
    T_era5=ds_ERA5.t.values
    if len(T_era5[~np.isnan(T_era5)])==0:
        print('empty T in ERA5, take 2-day mean instead')
        ds_ERA5=xr.open_mfdataset(fList)\
            .sel(time=slice(stime.strftime('%Y-%m-%d'),(stime+pd.Timedelta(2,'D')).strftime('%Y-%m-%d')))\
            .sel(longitude=124.16,latitude=24.33,method='nearest').squeeze()
        ds_ERA5=ds_ERA5.mean(dim='time')

    era5=pd.DataFrame({'HGHT':ds_ERA5.z.values/9.8,
                       'PRES':ds_ERA5.level,
                       'TEMP':ds_ERA5.t.values-273.15,
                       'qv':ds_ERA5.q.values*1000.0,
                       'U':ds_ERA5.u.values,
                       'V':ds_ERA5.v.values})
    return era5.sort_values('HGHT')

def unify_ERA5(snd,stn,stime,ztop):
    a=snd.dropna(subset=['U','V','TEMP','qv'],how='any')
    #vi_snd=intp_sounding(a,ztop)
    era5=get_ERA5_sounding(stime,lonlat[stn][0],lonlat[stn][1])
    final=pd.concat([a[a.HGHT<=6000],era5[era5.HGHT>=6500]])
    #vi_final=pd.concat([intp_sounding(final,6500),era5[(era5.HGHT>=6500)&(era5.HGHT<=ztop)]])
    final_lower=intp_sounding(final,7500)
    vi_final=pd.concat([final_lower[final_lower.HGHT<6500],era5[era5.HGHT>=6500]])
    return vi_final

def plot_comp(ori_snd,vi_snd,era5,ztop,stime,stn):
    varList=['PRES','TEMP','qv','U','V']
    uList=['(hPa)','(degC)','(g/kg)','(m/s)','(m/s)']
    plt.close()
    fig,grid=plt.subplots(1,len(varList),figsize=(12,6))
    for ax,var,u in zip(grid,varList,uList):
        ax.plot(ori_snd[var],ori_snd.HGHT/1000.0,'rx-',label='snd')
        ax.plot(era5[var],era5.HGHT/1000.0,'b+-',label='era5')
        ax.plot(vi_snd[var],vi_snd.HGHT/1000.0,'g-',lw=3,alpha=0.4,label='unified snd')
        if var=='PRES':
            ax.legend()
        ax.set_ylim(0,ztop/1000.0)
        ax.set_yticks(np.arange(0,ztop/1000.0,2))
        ax.set_title(f'{var} {u}')
        ax.grid()
    plt.suptitle(stime.strftime('%Y-%m-%d'+' '+stn),fontsize=20)
    return

def intp_sounding(snd,ztop=20000,dz=100):
    hgt = np.linspace(0, ztop, int(ztop/dz)+1)
    # Use the vertical interpolation function
    vip = vertical_interpolate_by_height(snd['HGHT'], snd['PRES'], hgt, PRES=True)
    vit = vertical_interpolate_by_height(snd['HGHT'], snd['TEMP'], hgt)
    viqv = vertical_interpolate_by_height(snd['HGHT'], snd['qv'], hgt)
    viu = vertical_interpolate_by_height(snd['HGHT'], snd['U'], hgt)
    viv = vertical_interpolate_by_height(snd['HGHT'], snd['V'], hgt)
    vi_snd=pd.DataFrame({'HGHT':hgt,'PRES':vip,'TEMP':vit,'qv':viqv,'U':viu,'V':viv})
    return vi_snd

lonlat={'47918':[124.16,24.33],
        '46692':[121.44202,24.997646],
       }

if __name__=='__main__':
    workingDir='./test/'
    '''
    stn='47918'
    #stime=datetime(2016,1,7)
    stime=datetime(2006,1,11)
    stime=datetime(2007,1,25)
    stime=datetime(2008,3,13)
    stime=datetime(2006,10,7)
    stime=datetime(2016,4,1) #test05
    #stime=datetime(2016,3,1) #test06
    #stime=datetime(2004,4,22) #test07
    stime=datetime(2006,4,11) #test08
    #stn='46692'
    #stime=datetime(2004,5,22)
    #stime=datetime(2010,9,12)
    [ori_snd,lfc,lcl]=getSnd(workingDir,stn,stime)

    ztop=20000
    #vi_snd=intp_sounding(ori_snd,ztop)
    snd=unify_ERA5(ori_snd,stn,stime,ztop)

    #vi_snd=intp_sounding(snd,ztop)
    era5=get_ERA5_sounding(stime,lonlat[stn][0],lonlat[stn][1])

    plot_comp(ori_snd,snd,era5,ztop,stime,stn)
    snd2ini(workingDir,snd,'ish',stime,'test08')
    '''
    #summer SW2AT
    #test case: 20090827 20080715
    #test case: 20180616
    stn='46692'
    stime=datetime(2018,6,16) #test_at027
    #stime=datetime(2010,7,27) #test_top 001
    [ori_snd,lfc,lcl]=getSnd(workingDir,stn,stime)
    print(ori_snd.head())
    ztop=20000
    #vi_snd=intp_sounding(ori_snd,ztop)
    snd=unify_ERA5(ori_snd,stn,stime,ztop)
    #vi_snd=intp_sounding(snd,ztop)
    era5=get_ERA5_sounding(stime,lonlat[stn][0],lonlat[stn][1])

    plot_comp(ori_snd,snd,era5,ztop,stime,stn)
    snd2ini(workingDir,snd,'tpe',stime,'test_at027')
    #plotSnd(workingDir,stn,stime,snd,'test',30000)
    #print(lcl,lfc)
    #raw_skewt(snd,stn,stime.strftime('%Y-%m-%d'),'skewt.png')
    
