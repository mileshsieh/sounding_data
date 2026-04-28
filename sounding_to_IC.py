import pandas as pd
import sndUtils as su
import numpy as np
import os
from datetime import datetime, timedelta
import matplotlib.pyplot as plt

def chkDir(workingDir):

    for subdir in ['sounding_data','ini_data','ini_npy','ini_figure','interp_npy']:
        path=workingDir+subdir
        if not os.path.isdir(path):
            os.mkdir(path)
    return


if __name__=='__main__':
    ztop=20000

    #specific dates
    workingDir='./summer_SW2AT/'
    #workingDir='./LCD_winter/'

    #conssecetive dates
    #workingDir='./orographic/'
    chkDir(workingDir)
    if 'orographic' in workingDir:
        stn='47918'
        stime=datetime(2016,1,30)
        etime=datetime(2016,2,6)

        sndList=[]
        while stime <= etime:
            [ori_snd,LFC,LCL]=su.getSnd(workingDir,stn,stime)
            if ori_snd is None:
                print('no data at %s on %s'%(stn,stime.strftime('%Y%m%d')))
                stime=stime+timedelta(days=1)
                continue
            if ori_snd.PRES[0]<700:
                print('no data below 700 mb at %s on %s'%(stn,stime.strftime('%Y%m%d')))
            u_snd=su.unify_ERA5(ori_snd,stn,stime,ztop)
            era5=su.get_ERA5_sounding(stime,su.lonlat[stn][0],su.lonlat[stn][1])
        
            su.plot_comp(ori_snd,u_snd,era5,ztop,stime,stn)
            plt.savefig(workingDir+'ini_figure/%s.%s.png'%(stn,stime.strftime('%Y%m%d')))
            #save interpolated data for training later
            ini_data=su.snd2ini(workingDir,u_snd,'ish',stime)

            stime=stime+timedelta(days=1)
    elif 'LCD_winter' in workingDir:
        tmp=pd.read_fwf(workingDir+'LCD.2001to2020.txt',names=['date'],dtype={'date':str})
        dateList=[datetime.strptime(x,'%Y%m%d') for x in tmp.date]
        for stime in dateList:
            for stn,stnName in zip(['47918',],['ish',]):
                print(stn,stnName,stime)
                [ori_snd,LFC,LCL]=su.getSnd(workingDir,stn,stime)
                if ori_snd is None:
                    print('no data at %s on %s'%(stn,stime.strftime('%Y%m%d')))
                    continue

                u_snd=su.unify_ERA5(ori_snd,stn,stime,ztop)
                era5=su.get_ERA5_sounding(stime,su.lonlat[stn][0],su.lonlat[stn][1])
        
                su.plot_comp(ori_snd,u_snd,era5,ztop,stime,stn)
                plt.savefig(workingDir+'ini_figure/%s.%s.png'%(stn,stime.strftime('%Y%m%d')))
                #save interpolated data for training later
                ini_data=su.snd2ini(workingDir,u_snd,stnName,stime)
    else:
        #讀取特定日期
        #tag='sw'
        #tmp=pd.read_csv(workingDir+f'run4_{tag}.txt',names=['date'],dtype={'date':str,})
        tag='LCD'
        tmp=pd.read_csv(workingDir+f'{tag}_warm_season.2001-2020.csv',names=['date'],dtype={'date':str,})
        dateList=[datetime.strptime(x,'%Y%m%d') for x in tmp.date]
        for i,stime in enumerate(sorted(dateList)):
            for stn,stnName in zip(['46692',],['tpe',]):
                print(i,f'{tag}{i+1:04}',stn,stnName,stime)
                [ori_snd,LFC,LCL]=su.getSnd(workingDir,stn,stime)
                if ori_snd is None:
                    print('no data at %s on %s'%(stn,stime.strftime('%Y%m%d')))
                    continue
                u_snd=su.unify_ERA5(ori_snd,stn,stime,ztop)
                era5=su.get_ERA5_sounding(stime,su.lonlat[stn][0],su.lonlat[stn][1])
            
                su.plot_comp(ori_snd,u_snd,era5,ztop,stime,stn)
                plt.savefig(workingDir+'ini_figure/%s.%s_%s.png'%(stn,stime.strftime('%Y%m%d'),f'{tag}{i+1:04}'))
                ini_data=su.snd2ini(workingDir,u_snd,'tpe',stime,f'{tag}{i+1:04}')
    
    
