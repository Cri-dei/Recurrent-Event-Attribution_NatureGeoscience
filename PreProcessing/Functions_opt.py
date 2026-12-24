# -*- coding: utf-8 -*-
"""
Created on Wed May  3 14:28:17 2023

@author: Cristina
"""

#%%%######## Moving average percentile 30 days ###########
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_agg import FigureCanvasAgg
from shapely.geometry import mapping
import pandas as pd

def Growing_season(ds,start_m, end_m):
    
    list_month=np.arange(start_m,end_m+1)
    V_gs=ds.isel(time=ds.time.dt.month.isin(list_month))

    return V_gs

def Composite_plot_agg(Heat_Index,percv):

    HeatInd_20 = Heat_Index.where(Heat_Index.time.dt.year >= 2000, drop=True)
    HeatInd_past = Heat_Index.where(Heat_Index.time.dt.year < 2000, drop=True)

    Heat_all_s=Heat_Index.sum(dim='time')
    Heat_20_s= HeatInd_20.sum(dim='time')
    Heat_past_s= HeatInd_past.sum(dim='time')

    Perc_resptot=Heat_20_s*100/(Heat_past_s+Heat_20_s)

    
    Heat_all = Heat_all_s.where(Heat_all_s > 0)
    Heat_20 = Heat_20_s.where(Heat_20_s> 0)
    Heat_past = Heat_past_s.where(Heat_past_s> 0)  
    

    
    fig, axs = plt.subplots(ncols=2, nrows=2, sharex=True, sharey=True)
    fig.subplots_adjust(hspace=0.8, wspace=0.8)  # add more white space between rows

    Heat_all.plot(ax=axs[0, 0])
    axs[0, 0].set_title('Sum all Heat_Index, p=' +str(percv))
#    axs[0, 0].set_ylim([2000, 3000])
    
    Heat_past.plot(ax=axs[0, 1])
    axs[0, 1].set_title('Sum hot days before 2000')
#    axs[0, 1].set_ylim([1500, 3000])
    
    Heat_20.plot(ax=axs[1, 0])
    axs[1,0].set_title('Sum hot days after 2000')
 #   axs[1, 0].set_ylim([1500, 3000])
    
    
    Perc_resptot.plot(ax=axs[1, 1])
    axs[1, 1].set_title('Percentage hot days after 2000/tot')
  #  axs[1, 1].set_ylim([2000, 3000])
    
    xal=Heat_all.sel(latitude=50.50,
                      longitude=4.1,method='nearest').values
    
    x20=Heat_20.sel(latitude=50.50,
                      longitude=4.1,method='nearest').values
    
    xpast=Heat_past.sel(latitude=50.50,
                      longitude=4.1,method='nearest').values
    
    xperc=Perc_resptot.sel(latitude=50.50,
                      longitude=4.1,method='nearest').values
    
    print("All =", xal, "sum =", x20+xpast, " perc calculated:", xperc, "perc_numeric:", x20*100/xal)
    
    fig.tight_layout()
    
    plt.show()
    
    canvas = FigureCanvasAgg(fig)
    canvas.draw()
    image = np.array(canvas.renderer.buffer_rgba())

   # plt.close(fig)

    return image




def Mov_Percentile(Ref,Actual,window_size,perc):

# Compute the index range for each time step
    half_window = (window_size - 1) // 2
    time_index = np.arange(half_window, Actual.shape[0] - half_window)

# Initialize an array to store the percentiles
    percentiles = np.zeros_like(Ref)

    for t in time_index:

        data=  Ref[t-half_window: t+ half_window]
        percentile= data.quantile(perc, dim="time")
        # Store the result
        percentiles[t] = percentile

    percentiles[0:half_window]=percentiles[half_window]
    percentiles[Ref.shape[0] - half_window:Ref.shape[0]]=percentiles[Ref.shape[0] - half_window-1]

    return percentiles

#binary and count for year

def Bin_count(Extreme, typ_data):
       
    Bin=Extreme.where(Extreme > 0, other=0)
    Bin.values=np.where(Bin> 0, 1, 0)
    
    if typ_data=="Eobs":
        Y_Extreme_count = Bin.groupby('time.year').sum(dim='time')    
    
    if typ_data=="ERA5Land":
        Y_Extreme_count = Bin.groupby('forecast_reference_time.year').sum(dim='forecast_reference_time')       
       
    return Y_Extreme_count

def All_count_bin(Extreme):
    
    Bin=Extreme.where(Extreme > 0, other=0)
    Bin.values=np.where(Bin> 0, 1, 0)
    A_Extreme_count = Bin.sum(dim='time')
    
    return A_Extreme_count



def average_da(self, dim=None, weights=None):
    """
    weighted average for DataArrays
    From:https://github.com/pydata/xarray/issues/422
    Parameters
    ----------
    dim : str or sequence of str, optional
        Dimension(s) over which to apply average.
    weights : DataArray
        weights to apply. Shape must be broadcastable to shape of self.

    Returns
    -------
    reduced : DataArray
        New DataArray with average applied to its data and the indicated
        dimension(s) removed.

    """

    if weights is None:
        return self.mean(dim)
    else:
        if not isinstance(weights, xray.DataArray):
            raise ValueError("weights must be a DataArray")

        # if NaNs are present, we need individual weights
        if self.notnull().any():
            total_weights = weights.where(self.notnull()).sum(dim=dim)
        else:
            total_weights = weights.sum(dim)

        return (self * weights).sum(dim) / total_weights

def get_lat_name(ds):
    for lat_name in ['lat', 'latitude']:
        if lat_name in ds.coords:
            return lat_name
    raise RuntimeError("Couldn't find a latitude coordinate")
    

def spatial_mean(ds):
    lat = ds[get_lat_name(ds)]
    weight = np.cos(np.deg2rad(lat))
    weight /= weight.mean()
    other_dims = set(ds.dims) - {'time','member_id'}
    return (ds * weight).mean(other_dims)

def Weight_mean(var):
   
    weights = np.cos(np.deg2rad(var.latitude))
    weights.name = "weights"

    da_hist_weighted = var.weighted(weights)
    ds_mean = da_hist_weighted.mean(dim=('longitude','latitude'))
    
   # plt.figure()
   # ds_mean.plot()
    
    return ds_mean


def clip_shap(dsv, Shapef):
    
    dsv=dsv.rio.set_spatial_dims(x_dim="longitude", y_dim="latitude", inplace=True)
    dsv=dsv.rio.write_crs("epsg:4326", inplace=True) 
    
    dsv_clip=dsv.rio.clip(Shapef.geometry.apply(mapping), Shapef.crs, drop=False)
    
    return dsv_clip


def Hot_days_fixquant(T_pres, year_cal, prob_lev):

        #T_ref=T_pres.where(T_pres.time.dt.year <= year_cal, drop=True)
        T_ref=T_pres.sel(time=T_pres.time.dt.year <= year_cal)## Fixed quantile in reference period
        Perc_fixed=T_ref.quantile(prob_lev, dim="time")
        
        # Sum Hot days
        Hotdays_per= T_pres.where(T_pres > Perc_fixed)       
        
        return Hotdays_per
    
    
    
def Seasonal_y_variation(P_mean,varname):
    
        
    # Select spring (March to May), summer (June to August), and autumn (September to November)
    p_gp = P_mean.where((P_mean['time.month'] >= 3) & (P_mean['time.month'] <= 11), drop=True)
    
    
    # Select spring (March to May), summer (June to August), and autumn (September to November)
    p_spring = P_mean.where((P_mean['time.month'] >= 3) & (P_mean['time.month'] <= 5), drop=True)
    p_summer = P_mean.where((P_mean['time.month'] >= 6) & (P_mean['time.month'] <= 8), drop=True)
    p_autumn = P_mean.where((P_mean['time.month'] >= 9) & (P_mean['time.month'] <= 11), drop=True)
    p_winter = P_mean.where((P_mean['time.month'] == 12) |  (P_mean['time.month'] <= 2), drop=True)
    
    #Overall Sum
    p_spring_sum = p_spring.groupby('time.year').sum(dim='time')
    p_summer_sum = p_summer.groupby('time.year').sum(dim='time')
    p_autumn_sum = p_autumn.groupby('time.year').sum(dim='time')
    p_gp_sum = p_gp.groupby('time.year').sum(dim='time')
    p_winter_sum = p_winter.groupby('time.year').sum(dim='time')
    
    plt.figure()
    p_gp_sum.plot()
  
    ##########################%%%%%%% Save figure #%%%%%%%%%%%%%%%%%%%%%%%%%%%
   
    
    plt.figure(4)
    fig, ax = plt.subplots(figsize=(8, 4), layout='constrained')
    ax.plot(p_gp_sum.year, p_gp_sum.values, label='Spring-Summer-Autumn')  # Plot some data on the axes.
    ax.plot(p_summer_sum.year, p_summer_sum.values, label='Summer') 
    ax.plot(p_spring_sum.year, p_spring_sum.values, label='Spring') 
    ax.plot(p_autumn_sum.year, p_autumn_sum.values, label='Autumn') 
    ax.plot(p_winter_sum.year, p_winter_sum.values, label='Winter') 
    ax.set_xlabel('Years')  # Add an x-label to the axes.
    ax.set_ylabel(varname)  # Add a y-label to the axes.
    ax.set_title(varname)  # Add a title to the axes.
    ax.legend()  # Add a legend.
    plt.legend(loc='upper left')
    
    filen1 = 'Total '+ varname + ' seasonality variation.png'
    plt.savefig(filen1, dpi=900)
    
    return p_gp_sum



def Plot_correlation(temp_amax,prec_amax,time_amax,list_y, var1name,var2name,save, units1, units2, plot_dir):
      
    plt.figure(figsize=(10, 6))
    plt.scatter(temp_amax,prec_amax)
    
    # define year_col as the column of years
    year_col = time_amax
    
    # loop through each year and plot the corresponding data points with a different color
    for year in list_y:
        year_mask = (year_col == year)  # assume you have a column of year information
        plt.scatter(  temp_amax[year_mask],prec_amax[year_mask],label=str(year))
    
    # name file
    
    ftitl="Correlation "+var1name+ " - " +var2name
    
    xlabnam=var1name+" ["+ units1+"]"
    ylabnam=var2name+" ["+ units2+"]"
    
    # add axis labels and legend
    plt.xlabel(xlabnam)
    plt.ylabel(ylabnam)
    plt.title(ftitl)  
    plt.legend( loc='upper right')
    plt.show()
    
    if save=="Yes":
        plt.savefig(f"{plot_dir}/{ftitl}.png", dpi=900)
     
    # display the plot
    return 



def Plot_correlation_grad_y(temp_amax, prec_amax, time_amax, list_y, var1name, var2name, save, units1, units2, plot_dir,abxyline):
    plt.figure(figsize=(12, 8))

    # Scatter plot with gradient based on time_amax
    sc = plt.scatter(temp_amax, prec_amax, c=time_amax, cmap='YlOrBr', s=30)

    # Add colorbar
    cbar = plt.colorbar(sc)
    cbar.set_label("Year", fontsize=13)

    # Define four distinct colors for selected years
    colors = ['cyan', 'blue', 'green', 'yellowgreen', 'red', 'purple']
    
    # Overlay selected years with specific colors (without black edges)
    for i, year in enumerate(list_y):
        year_mask = (time_amax == year)
        plt.scatter(temp_amax[year_mask], prec_amax[year_mask], 
                    color=colors[i % len(colors)], label=f"Year {year}", s=70)

    # Labels and title
    ftitl = f"Correlation {var1name} - {var2name}"
    

    if abxyline == "Yes":
        plt.axhline(-90, color='gray', linestyle='--')
        plt.axvline(55, color='gray', linestyle='--')
        ftitl = f"Correlation {var1name} - {var2name}_line"
    
    plt.xlabel(f"{var1name} [{units1}]", fontsize=13)
    plt.ylabel(f"{var2name} [{units2}]", fontsize=13)
#    plt.title(ftitl)
    plt.legend(loc='upper right',fontsize=13)


    if save == "Yes":
        plt.savefig(f"{plot_dir}/{ftitl}_grad_Y.png", dpi=900)
 
    plt.show()

    return



def Plot_correlation_gradient(temp_amax, prec_amax, time_amax, var1name, var2name, save, units1, units2, plot_dir):
    plt.figure(figsize=(10, 6))

    # Scatter plot with color gradient based on time_amax
    sc = plt.scatter(temp_amax, prec_amax, c=time_amax, cmap='YlOrBr', s=50)

    # Add colorbar to indicate years
    cbar = plt.colorbar(sc)
    cbar.set_label("Year")

    # Labels and title
    ftitl = f"Correlation {var1name} - {var2name}"
    plt.xlabel(f"{var1name} [{units1}]")
    plt.ylabel(f"{var2name} [{units2}]")
    plt.title(ftitl)

    plt.show()

    if save == "Yes":
        plt.savefig(f"{plot_dir}/{ftitl}_grad.png", dpi=900)

    return



def summed_var(df,var, YYsum):
    # Define the starting and ending year from the dataframe index
    start_year = df.index.year.max()  # Last year in the dataframe
    end_year = df.index.year.min()  # First year in the dataframe
    
    # Initialize results dictionary
    results = {}
    
    # Loop through in 5-year blocks
    while start_year >= end_year:
        block_start = start_year - YYsum  # Defines the range (e.g., 2023-2019)
        block_label = f"{block_start}-{start_year}"  # Label for the block
    
        # Select data within the range
        mask = (df.index.year >= block_start) & (df.index.year <= start_year)
        results[block_label] = df.loc[mask, var].sum()
    
        # Move to the previous 5-year period
        start_year -= YYsum + 1
    
    # Convert to DataFrame
    df_grouped = pd.DataFrame.from_dict(results, orient="index", columns=["sum"])
    
    return df_grouped



def summed_var1(df,var, YYsum):
    # Define the starting and ending year from the dataframe index
    start_year = df.year.max()  # Last year in the dataframe
    end_year = df.year.min()  # First year in the dataframe
    
    # Initialize results dictionary
    results = {}
    
    # Loop through in 5-year blocks
    while start_year >= end_year:
        block_start = start_year - YYsum  # Defines the range (e.g., 2023-2019)
        block_label = f"{block_start}-{start_year}"  # Label for the block
    
        # Select data within the range
        mask = (df.year >= block_start) & (df.year <= start_year)
        results[block_label] = df.loc[mask, var].sum()
    
        # Move to the previous 5-year period
        start_year -= YYsum + 1
    
    # Convert to DataFrame
    df_grouped = pd.DataFrame.from_dict(results, orient="index", columns=["sum"])
    
    return df_grouped




def Plot_corr_sum(temp_amax,prec_amax,time_amax,t_g,var1name,var2name,save, units1, units2,plot_dir):
    
    plt.figure()
    plt.scatter(temp_amax,prec_amax, c=time_amax , cmap='YlOrBr', s=50)
    plt.colorbar(label='Year')
    plt.show()
 
    # name file
    
    ftitl="Correlation "+var1name+ " - " +var2name + " CUM " + str(t_g) +" Years"
    
    xlabnam=var1name+" ["+ units1+"]"
    ylabnam=var2name+" ["+ units2+"]"
    
    # add axis labels and legend
    plt.xlabel(xlabnam)
    plt.ylabel(ylabnam)
    plt.title(ftitl)  
    plt.legend( loc='upper right')
    plt.show()
    
    if save=="Yes":
        plt.savefig(f"{plot_dir}/{ftitl}.png", dpi=900)

    # display the plot
    return 

def Plot_correlation_old(temp_amax,prec_amax, var1name,var2name,save, units1, units2):
      
    plt.figure()
    plt.scatter(temp_amax,prec_amax)
    
    # define year_col as the column of years
    year_col = prec_amax.year
    
    # loop through each year and plot the corresponding data points with a different color
    for year in range(2018, 2023):
        year_mask = (year_col == year)  # assume you have a column of year information
        plt.scatter(  temp_amax[year_mask],prec_amax[year_mask],label=str(year))
    
    # name file
    
    ftitl="Correlation "+var1name+ " - " +var2name
    
    xlabnam=var1name+" ["+ units1+"]"
    ylabnam=var2name+" ["+ units2+"]"
    
    # add axis labels and legend
    plt.xlabel(xlabnam)
    plt.ylabel(ylabnam)
    plt.title(ftitl)  
    plt.legend( loc='upper right')
    plt.show()
    
    if save=="Yes":
        plt.savefig(ftitl+".png", dpi=900)
       
    # display the plot
    return 


def cut(data1):
    
    min_lat =50.2 #South
    max_lat = 50.8 #North
    min_lon = 3.5 #West
    max_lon=4.3#Est
    
    cutted_dataset=data1.sel(latitude=slice(min_lat,max_lat),
                      longitude=slice(min_lon,max_lon))
    return  cutted_dataset

def cutEra5(data1):
    
    min_lat =50.2 #South
    max_lat = 50.8 #North
    min_lon = 3.5 #West
    max_lon=4.3#Est
    
    cutted_dataset1=data1.sel(latitude=slice(max_lat, min_lat),
                      longitude=slice(min_lon,max_lon))
    return  cutted_dataset1



def Cumulative_rainf_deficit_perdays(prec, evap, m_time, year_list, save_plot, plot_dir, titl):
    """
    Calculate cumulative precipitation deficit per day and generate a plot.

    Parameters:
    - prec: Precipitation data (array-like).
    - evap: Evaporation data (array-like).
    - m_time: Time data (array-like, pandas datetime format).
    - year_list: List of years to consider for the analysis.
    - save_plot: "Yes" to save the plot, otherwise no plot will be saved.
    - plot_dir: Directory to save the plot if save_plot is "Yes".

    Returns:
    - GG: DataFrame with precipitation deficit and other derived fields.
    """

    # Create a DataFrame with input data
    GG = pd.DataFrame(data={'p_era': prec, 'e_era': evap})
    GG["PE_Era"] = prec - evap
    GG["Year"] = m_time.dt.year
    GG["Day"] = m_time.dt.day
    GG["Month"] = m_time.dt.month
    GG["Date"] = m_time

    # Initialize the plot
    plt.figure(figsize=(10, 6))

    # Loop over each year in the year_list
    for year in year_list:
        # Filter data for the specific year range
        x1 = GG[(GG.Date >= f"{year}-04-01") & (GG.Date <= f"{year+1}-04-01")].copy()

        # Compute cumulative deficit and assign to a new column
        x1.loc[:, 'Cum1'] = x1.PE_Era.cumsum(axis=0).values * -1

        # Create an array for x-axis (number of days since April 1)
        l1 = np.arange(0, len(x1))

        # Plot the cumulative deficit
        plt.plot(l1, x1['Cum1'], label=f"{year}-{year+1}")

    # Customize the plot
    plt.xlabel("Number of days from April 1")
    plt.ylabel("Precipitation deficit: E-P")
    plt.axhline(0, color='black', linestyle='--', label='Zero Line')
    plt.legend(loc='upper right')
    plt.title(titl+" :Cumulative Precipitation Deficit Over Time" )

    # Show the plot
    plt.tight_layout()
    plt.show()

    # Save the plot if specified
    if save_plot == "Yes":
        #plt.savefig(f"{plot_dir}/PrecipitationRMI_deficit_intime.png", dpi=900)
        plt.savefig(f"{plot_dir}/{titl}.png", dpi=900)
        
    return GG




def Cumulative_return_period(prec, evap, m_time, year_list, save_plot, plot_dir, plt_name):
    """
    Calculate cumulative precipitation deficit per day and generate a plot.

    Parameters:
    - prec: Precipitation data (array-like).
    - evap: Evaporation data (array-like).
    - m_time: Time data (array-like, pandas datetime format).
    - year_list: List of years to consider for the analysis.
    - save_plot: "Yes" to save the plot, otherwise no plot will be saved.
    - plot_dir: Directory to save the plot if save_plot is "Yes".

    Returns:
    - GG: DataFrame with precipitation deficit and other derived fields.
    """


    prec=P_rmi_weight.values
    evap=E_Era5_weight.values
    m_time=E_rmi_weight.time
    
    GG = pd.DataFrame(data={'p_era': prec, 'e_era': evap})
    GG["PE_Era"] = evap - prec
    GG["Year"] = m_time.dt.year
    GG["Day"] = m_time.dt.day
    GG["Month"] = m_time.dt.month
    GG["Date"] = m_time
    
    return_period_colors = {
        2: "red",
        20: "blue",
        50: "cyan"
    }
    
    # DataFrame to store cumulative values for each year
    cumulative_table = pd.DataFrame()
    PE_retperiod = pd.DataFrame(columns=['2', '20', '50'])
    
    # Initialize the plot
    plt.figure(figsize=(10, 6))
    
    for year in range(1961, 1995):
        # Filter data for the specific year range
        x1 = GG[(GG.Date >= f"{year}-04-01") & (GG.Date <= f"{year+1}-04-01")].copy()
    
        # Compute cumulative deficit
        x1['Cum1'] = x1.PE_Era.cumsum(axis=0).values
    
        # Add 'Cum1' as a new column in the cumulative_table
        # Reset index to align rows properly
        cumulative_table[year] = x1['Cum1'].reset_index(drop=True) 
        
        # Create an array for x-axis (number of days since April 1)
        l1 = np.arange(0, len(x1))
    
        # Plot the cumulative deficit
        plt.plot(l1, x1['Cum1'], label=f"{year}-{year+1}")
    

        
    for i in range(0,364):
        
        # Step 1: Sort the data in descending order
        sorted_PE = np.sort(cumulative_table.iloc[i])
           
        N = len(sorted_PE)
        ranks = np.arange(1, N + 1)
        empirical_probs = ranks / (N + 1)
    
        # Step 3: Convert return periods to cumulative probabilities
        return_periods = [2, 20, 50]
        cumulative_probs = [1 - (1 / rp) for rp in return_periods]
    
        # Step 4: Interpolate to find precipitation values for the return periods
        PE_values = np.interp(cumulative_probs, empirical_probs, sorted_PE)
    
        # Step 5: Add PE_values as a new row in PE_retperiod
        PE_retperiod.loc[i] = PE_values     
    
    if not PE_retperiod.empty:  # Check if PE_retperiod has data
            for col, rp in zip(PE_retperiod.columns, [2, 20, 50]):  # Assumes PE_retperiod.columns correspond to return periods
                plt.plot(
                    np.arange(len(PE_retperiod)), 
                    PE_retperiod[col], 
                    label=f"Return Period: {rp} years", 
                    linestyle="--",
                    linewidth=2.5, 
                    color=return_period_colors[rp]  # Use the predefined color for each return period
                )
                
                
    PE_retperiod2=PE_retperiod
            
    # Customize the plot
    plt.xlabel("Number of days from April 1")
    plt.ylabel("Precipitation deficit: E-P")
    plt.axhline(0, color='black', linestyle='--', label='Zero Line')
    plt.legend(loc='lower left')
    plt.title(plt_name+": Cumulative Precipitation Deficit Over Time")
    
    # Save the plot if specified
    if save_plot == "Yes":
        plt.savefig(f"{plot_dir}/{plt_name}_AEdeficitReturnPeriod.png", dpi=900)

    
    #%## Normal plot
    
    
    year_list= [1976, 2017, 2018, 2019, 2020, 2021, 2022]
    
    
    # Initialize the plot
    plt.figure(figsize=(10, 6))
    
    for year in year_list:
        
        # Filter data for the specific year range
        x1 = GG[(GG.Date >= f"{year}-04-01") & (GG.Date <= f"{year+1}-04-01")].copy()
    
        # Compute cumulative deficit
        x1['Cum1'] = x1.PE_Era.cumsum(axis=0).values
    
        # Add 'Cum1' as a new column in the cumulative_table
        # Reset index to align rows properly
        cumulative_table[year] = x1['Cum1'].reset_index(drop=True) 
        
        # Create an array for x-axis (number of days since April 1)
        l1 = np.arange(0, len(x1))
    
        # Plot the cumulative deficit
        plt.plot(l1, x1['Cum1'], label=f"{year}-{year+1}")
    
    
    if not PE_retperiod2.empty:  # Check if PE_retperiod has data
            for col, rp in zip(PE_retperiod2.columns, [2, 20, 50]):  # Assumes PE_retperiod.columns correspond to return periods
                plt.plot(
                    np.arange(len(PE_retperiod2)), 
                    PE_retperiod2[col], 
                    label=f"Return Period: {rp} years", 
                    linestyle="--",
                    linewidth=2.5, 
                    color=return_period_colors[rp]  # Use the predefined color for each return period
    
                )
    
    # Customize the plot
    plt.xlabel("Number of days from April 1")
    plt.ylabel("Precipitation deficit: E-P")
    plt.axhline(0, color='black', linestyle='--', label='Zero Line')
    plt.legend(loc='lower left')
    plt.title(plt_name+ ": Cumulative Precipitation Deficit Over Time")
    
    # Save the plot if specified
    if save_plot == "Yes":
        plt.savefig(f"{plot_dir}/{plt_name}_AEdeficitRP_selectedyears.png", dpi=900)

    return x1






def Cumulative_return_period_old(prec, evap, m_time, year_list, save_plot, plot_dir):
    """
    Calculate cumulative precipitation deficit per day and generate a plot.

    Parameters:
    - prec: Precipitation data (array-like).
    - evap: Evaporation data (array-like).
    - m_time: Time data (array-like, pandas datetime format).
    - year_list: List of years to consider for the analysis.
    - save_plot: "Yes" to save the plot, otherwise no plot will be saved.
    - plot_dir: Directory to save the plot if save_plot is "Yes".

    Returns:
    - GG: DataFrame with precipitation deficit and other derived fields.
    """

    # Create a DataFrame with input data
    GG = pd.DataFrame(data={'p_era': prec, 'e_era': evap})
    GG["PE_Era"] = prec - evap
    GG["Year"] = m_time.dt.year
    GG["Day"] = m_time.dt.day
    GG["Month"] = m_time.dt.month
    GG["Date"] = m_time

    # Initialize the plot
    plt.figure(figsize=(10, 6))

    # Loop over each year in the year_list
    for year in range(1961,1995):
        # Filter data for the specific year range
        x1 = GG[(GG.Date >= f"{year}-04-01") & (GG.Date <= f"{year+1}-04-01")].copy()

        # Compute cumulative deficit and assign to a new column
        x1.loc[:, 'Cum1'] = x1.PE_Era.cumsum(axis=0).values * -1

        # Create an array for x-axis (number of days since April 1)
        l1 = np.arange(0, len(x1))

        # Plot the cumulative deficit
        plt.plot(l1, x1['Cum1'], label=f"{year}-{year+1}")

    # Customize the plot
    plt.xlabel("Number of days from April 1")
    plt.ylabel("Precipitation deficit: E-P")
    plt.axhline(0, color='black', linestyle='--', label='Zero Line')
    plt.legend(loc='upper right')
    plt.title("Cumulative Precipitation Deficit Over Time")

    # Show the plot
    plt.tight_layout()
    plt.show()

    # Save the plot if specified
    if save_plot == "Yes":
        plt.savefig(f"{plot_dir}/PrecipitationRMI_deficit_intime.png", dpi=900)

    return GG
















    
def Cumulative_rainf_deficit_perdays_old(prec, evap,m_time,year_list,save_plot,plot_dir):    

    GG = pd.DataFrame(data={ 'p_era': prec, 'e_era': evap})
    

    GG["PE_Era"]=prec-evap
    GG["Year"]=m_time.time.dt.year
    GG["Day"]=m_time.time.dt.day
    GG["Month"]=m_time.time.dt.month
    GG["Date"]=m_time.time

    # Plot 
   
    plt.figure()
    
    for year in year_list:
        x1 = GG[(GG.Date >= str(year) + '-04-01') & (GG.Date <= str(year+1) + '-04-01')]
        x1['Cum1']=x1.PE_Era.cumsum(axis = 0).values*-1
        #l1=np.arange(1,len(x1)+1)
        l1=np.arange(0,len(x1))
        plt.plot(l1,x1.Cum1,label=f"{year}-{year+1}" )
        plt.xlabel("Number of days from April 1")
        plt.ylabel("Precipitation deficit: E-P")
        plt.legend( loc='upper right')   
       
    plt.show()
        
    plt.axhline(0, color='black', linestyle='--', label='Abline at x=0')   
    
    if save_plot=="Yes":
        plt.savefig(plot_dir+"PrecipitationRMI_deficit_intime.png", dpi=900)
    
    return GG








