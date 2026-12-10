"version18"
import numpy as np
import streamlit as st
import matplotlib.pyplot as plt
from tabulate import tabulate
import pandas as pd
import warnings
import os
from io import BytesIO
import base64
from The_Plotting_function import plot_region_a
from r_ab import calculate_r_ab
from r_bc import calculate_r_bc
from scipy.integrate import simpson
from emissivity_profile import (emission_flux_nu_region_a, emission_flux_nu_region_b, emission_flux_nu_region_c,)

from Temp_Profile import (temp_region_a, density_region_a, temp_region_b, density_region_b, temp_region_c, density_region_c,)

#st.write("ACCLUM-1.00")
#----------------------------------SECTION 1----------------------------------------------------------
# Suppress all warnings
#st.set_option('deprecation.showPyplotGlobalUse', False) 
warnings.filterwarnings("ignore")

#set version
st.sidebar.info(" ## Version 17")
st.sidebar.write("Developed by Pranjal Sharma")
st.sidebar.write("Under the guidance of Dr. C. Konar")

st.sidebar.markdown("[View Portfolio](https://pranjalsh22.wixsite.com/pranjalsharma)")
st.sidebar.markdown("[Email Suggestions and Ideas](mailto:Ps.Sharmapranjal@gmail.com)")
#st.sidebar.markdown("**Non-Commercial License:** Free for personal/research use.")

#----------------------------------SECTION 2----------------------------------------------------------



def display_img(image_file, preview_width=400):

    ext = os.path.splitext(image_file)[1].lower()

    if ext in [".jpg", ".jpeg"]:
        mime = "jpeg"
    elif ext == ".png":
        mime = "png"
    else:
        mime = "jpeg"   # safe fallback

    with open(image_file, "rb") as f:
        data = f.read()

    encoded = base64.b64encode(data).decode()

    st.markdown(
        f"""
        <div style="text-align:center;">
            <img src="data:image/{mime};base64,{encoded}" 
                 style="max-width:90%; width:{preview_width}px; 
                        border:4px solid #ccc; 
                        box-shadow:5px 5px 15px rgba(0,0,0,0.3); 
                        border-radius:8px;">
        </div>
        """,
        unsafe_allow_html=True
    )

#constants
global G,m_sun_kg, c, sbc,pi, h,k 
G=6.67430e-11 #'''Nm2/kg2'''
m_sun_kg = 1.988e30 #'''kg'''#defined again in functioning
c=299792458 #'''m/s'''
sbc=5.67e-8 #watt/m2K4
pi=3.141592653589
h=6.62607015e-34 #J/Hz
k=1.380649e-23 #m2 kg /(Ks2)

FO1=3.2928e15
FO2=8.4922e15
if st.sidebar.checkbox('show constants'):
    st.sidebar.write('EO1=13.618 eV :s FO1=3.2928e15 Hz :s EO2=35.121 eV :s FO2=8.4922e15 Hz :s G=6.67430e-11 Nm2/kg2 :s m_sun_kg = 1.988e30 kg :s c=299792458 m/s :s sbc=5.67e-8 watt/m2K4 :s pi=3.141592653589 :s h=6.62607015e-34 J/Hz :s k=1.380649e-23 m2 kg /(Ks2)')

#----------------------------------SECTION 3----------------------------------------------------------

#pre-defining processes to be used later

#trapezoid rule integration
def integrate_curve(x, y,a=1,b=1): 
    integral = 0.0
    for i in range(1,len(x)):
        if y[i-1]!=np.inf and y[i]!=np.inf:
            dx = (x[i] - x[i-1]) #/a
            dy = (np.float128(y[i]) + np.float128(y[i-1])) #/b
            integral +=  (np.float128(dy)*np.float128(dx))#*(a*b)
    return integral

#to take data upto a certain value of x and y 
def snip_data(x, y, x1, x2):
    x = np.array(x)
    y = np.array(y)
    mask = (x >= x1) & (x <= x2)
    x_snipped = x[mask]
    y_snipped = y[mask]

    return x_snipped, y_snipped

#doesnt work through webapps but works on localhost
def save_data(dataframe):
    file_name = st.text_input("Please enter the name of the CSV file (without extension): ")
    file_name += ".csv"  # Add .csv extension
    if st.button("save data",key="1"):
            dataframe.to_csv(file_name, index=False)
            st.write(f"Data has been successfully saved to {file_name}.")
            #st.write(path_of_file(file_name))

#find schwarzchild radius
def Rs(m):
    r_s = 2*G*m/(c**2)
    return r_s

#temperature
def temp(rr):
    """
    Unified Shakura-Sunyaev disk temperature.

    rr = R / R_S
    """

    if rr < r_ab:
        return temp_region_a( rr, alpha_val, m_bh)

    elif rr < r_bc:
        return temp_region_b(rr, alpha_val, m_bh, mdot_ss, f1, eta_E)

    else:
        return temp_region_c( rr, alpha_val, m_bh, mdot_ss, f1, eta_E)
        
#integrating method
def simpsons_one_third_rule(ff, a, b, n,f):
    #print("in simpson's 1/3 rule")
    if n % 2 != 0:
        raise ValueError("Number of subintervals must be even.")

    h = (b - a) / n
    #print('h=',h)
    integral = ff(a) + ff(b)
    #print('integral 1 =',integral)
    for i in range(1, n):
        if i % 2 == 0:
            integral += 2 * ff(a + i * h)
            #print('integral 2 =',integral)
        else:
            integral += 4 * ff(a + i * h)
            #print('integral 2 =',integral)
    integral *= h/3
    #print('integral final =',integral)
    return integral

#defining funtion to be integrated
def ff(x):
    return (x**(5/3)) / (np.exp(x)-1)


def luminosity(f):
    #print('in luminosity function')

    A=64*(pi**2)*(r_i**2)*(k*t_i)**(8/3)
    B=3*(c**2)*(h**(5/3))
    const=(A/B)*f**(1/3)
    integration=simpsons_one_third_rule(ff,(h*f/(k*t_i)),(h*f/(k*t_o)),10000,f)
    lum=const*integration
    return lum

# ============================================================
# SECTION 3: REGION-WISE SPECTRAL LUMINOSITY
# ============================================================

def integrate_region_lnu(
    nu_hz,
    region,
    r_lower_rs,
    r_upper_rs,
    n_points=1201,
):
    """
    Integrate one disk region.

    Radial limits are in R/R_S.
    Integration uses physical radii in metres.
    Emission functions return W m^-2 Hz^-1.
    """

    if r_upper_rs <= r_lower_rs:
        return 0.0

    if n_points < 3:
        raise ValueError("n_points must be at least 3.")

    # Simpson integration requires an even number of intervals.
    if (n_points - 1) % 2 != 0:
        n_points += 1

    # App radial coordinate: R/R_S
    r_rs_values = np.linspace(
        r_lower_rs,
        r_upper_rs,
        n_points,
    )

    # Physical radius in metres.
    R_values = r_rs_values * r_s

    # Evaluate the corresponding region's spectral surface flux.
    if region == "a":

        F_nu = emission_flux_nu_region_a(
            nu_hz,
            r_rs_values,
            alpha_val,
            m_bh,
        )

    elif region == "b":

        F_nu = emission_flux_nu_region_b(
            nu_hz,
            r_rs_values,
            alpha_val,
            m_bh,
            mdot_ss,
            f1=f1,
            eta_E=eta_E,
            model=region_b_model,
        )

    elif region == "c":

        F_nu = emission_flux_nu_region_c(
            nu_hz,
            r_rs_values,
            alpha_val,
            m_bh,
            mdot_ss,
            f1=f1,
            eta_E=eta_E,
        )

    else:
        raise ValueError(
            "Region must be 'a', 'b', or 'c'."
        )

    # Integrand: R * F_nu(R)
    radial_integrand = R_values * F_nu

    return float(
        simpson(
            radial_integrand,
            x=R_values,
        )
    )


def luminosity2_components(nu_hz):
    """
    Calculate the separate spectral luminosities of regions a, b, c.

    Keeps the projected, isotropic-equivalent luminosity convention
    used by the existing app.
    """

    # Region (a): truncation radius -> a/b boundary.
    a_lower = r_i_rs
    a_upper = min(r_ab, r_o_rs)

    # Region (b): a/b boundary -> b/c boundary.
    b_lower = max(r_i_rs, r_ab)
    b_upper = min(r_bc, r_o_rs)

    # Region (c): b/c boundary -> outer disk radius.
    c_lower = max(r_i_rs, r_bc)
    c_upper = r_o_rs

    integral_a = integrate_region_lnu(
        nu_hz, "a", a_lower, a_upper
    )

    integral_b = integrate_region_lnu(
        nu_hz, "b", b_lower, b_upper
    )

    integral_c = integrate_region_lnu(
        nu_hz, "c", c_lower, c_upper
    )

    # F_nu is the emergent surface flux per face.
    # This prefactor preserves the old app's L_nu normalization.
    prefactor = 8.0 * pi * cos_i

    return {
        "a": prefactor * integral_a,
        "b": prefactor * integral_b,
        "c": prefactor * integral_c,
    }


def luminosity2(nu_hz):
    """
    Total spectral luminosity in W/Hz.

    Keeps the scalar interface used by the existing spectrum code.
    """

    components = luminosity2_components(nu_hz)

    return (
        components["a"]
        + components["b"]
        + components["c"]
    )

#THE ULTIMATE PLOTTER

def plot_log_scale(x_list, y_list,xo,xn,yo,yn,temperature=False,spectrumv=False,spectrume=False, show_points=True, interactive=True,xlabel='x',ylabel='y'):
    plt.figure()
    fig, ax = plt.subplots()
    p=np.random.randint(100)
    settings=st.checkbox("Graph settings",value=False,key="Graph_Settings")
      
    if spectrumv:
        #fill bg
        plt.fill_between(np.linspace(0,3e9,5),np.linspace(1e55,1.1e55,5),alpha=0.3,label='radio')
        plt.fill_between(np.linspace(3e9,3e12,5),np.linspace(1e55,1.1e55,5),alpha=0.3,label='microwave')
        plt.fill_between(np.linspace(3e12,2.99e14,5),np.linspace(1e55,1.1e55,5),alpha=0.3,label='infrared')
        plt.fill_between(np.linspace(3.01e14,7.5e14,5),np.linspace(1e55,1.1e55,5),alpha=0.3,label='visible')
        plt.fill_between(np.linspace(7.5e14,3e16,5),np.linspace(1e55,1.1e55,5),alpha=0.3,label='UV')
        plt.fill_between(np.linspace(3e16,3e19,5),np.linspace(1e55,1.1e55,5),alpha=0.3,label='X-ray')
        plt.fill_between(np.linspace(3e19,3e30,5),np.linspace(1e55,1.1e55,5),alpha=0.3,label='Gamma-ray')

        #to show F1 and F2
        if settings==True:
            
            FO12=st.checkbox("show frequency for 1st and second ionisation of oxygen",value=True,key=p*100+1)
            if FO12:
                plt.plot([FO1,FO1],[0,10**50],label='First ionisation of oxygen')
                plt.plot([FO2,FO2],[0,10**50],label='second ionisation of oxygen')
    if spectrume :
        p=220202
        
        #show spectrum lines
        h1=h/(1.60217663e-19*1e+3)
        plt.fill_between(np.linspace(0,h1*3e9,5),np.linspace(1e52,1.1e52,5),alpha=0.3,label='radio')
        plt.fill_between(np.linspace(h1*3e9,h1*3e12,5),np.linspace(1e52,1.1e52,5),alpha=0.3,label='microwave')
        plt.fill_between(np.linspace(h1*3e12,h1*2.9999e14,5),np.linspace(1e52,1.1e52,5),alpha=0.3,label='infrared')
        plt.fill_between(np.linspace(h1*3.0001e14,h1*7.5e14,5),np.linspace(1e52,1.1e52,5),alpha=0.3,label='visible')
        plt.fill_between(np.linspace(h1*7.5e14,h1*3e16,5),np.linspace(1e52,1.1e52,5),alpha=0.3,label='UV')
        plt.fill_between(np.linspace(h1*3e16,h1*3e19,5),np.linspace(1e52,1.1e52,5),alpha=0.3,label='X-ray')
        plt.fill_between(np.linspace(h1*3e19,h1*3e34,5),np.linspace(1e52,1.1e52,5),alpha=0.3,label='Gamma-ray')

    if show_points:
        plt.scatter(x_list, y_list, marker='.', linestyle='-')
        plt.plot(x_list, y_list, marker='.', linestyle='-')

    else:
        plt.plot(x_list, y_list)

    plt.xscale('log')
    plt.yscale('log')
    
    if settings:   
        grid=st.checkbox('see grid', key="Grid_option")
        if grid:
            plt.grid()
    plt.xlim(xo,xn)
    plt.ylim(yo,yn)      





    if temperature==True:
        x1=0
        x2=r_o_rs*10
        y1=0
        y2=tmax*10
        plt.xlim(x1,x2)
        plt.ylim(y1,y2)

    p+=4
    if settings:
        set_range=st.checkbox("set x and y range",key="Range_set",value=False)
        if set_range:
            x1=st.number_input("lower limit of x", format="%e", value=xo)
            x2=st.number_input("upper limit of x", format="%e", value=xn)
            y1=st.number_input("lower limit of y", format="%e", value=yo)
            y2=st.number_input("upper limit of y", format="%e", value=yn)
            plt.xlim(x1,x2)
            plt.ylim(y1,y2)
    # Add title and labels
    if xlabel=='x' or ylabel=='y':
        xlabel=name(x_values)
        ylabel=name(y_values)            
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    
    plt.legend()
    
    if interactive:
        st.pyplot(plt.gcf(), clear_figure=True)
    else:
        st.pyplot(plt.gcf())
    savethegraph()

#SIMPLER PLOTTER
def plotit(x_list, y_list,xlabel='x',ylabel='y'):
    plt.figure()
    fig, ax = plt.subplots()
    plt.plot(x_list, y_list)
    # Add title and labels
    if xlabel=='x' or ylabel=='y':
        xlabel=name(x_values)
        ylabel=name(y_values)            
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    savethegraph()
    st.pyplot()

#TO FIND INTENSITY
def intensity(t):
    y=[]
    for v in frequencies:
        i=2*h*(v**(3))/(c**2)*(1/(np.exp(h*v/k*t)-1))
        y.append(i)
    return y

#FREQUENCY SPECTRUM RANGE
def spectrum_category(frequency):
    
    if frequency < 3e9:  # Radio
        return "Radio"
    elif 3e9 <= frequency < 3e12:  # Microwave
        return "Microwave"
    elif 3e12 <= frequency < 4.3e14:  # Infrared
        return "Infrared"
    elif 4.3e14 <= frequency < 7.5e14:  # Visible
        return "Visible"
    elif 7.5e14 <= frequency < 3e16:  # Ultraviolet
        return "Ultraviolet"
    elif 3e16 <= frequency < 3e19:  # X-ray
        return "X-Ray"
    elif 3e19 <= frequency:  # Gamma-ray
        return "Gamma-ray"

#PATTERN OF 1,2,3...10,20,30...100,200,300... SO ON
def generate_pattern(n):
    result = []
    current = 1

    while current <= n:
        for i in range(1, 10):
                value = i * current
                if value > n:
                    break
                result.append(value)
        current *= 10
    for i in range(1,int(r_i_rs)):
        try:
            result.remove(i)
        except:
            continue
    return result

def savethegraph():
    return
    #name=st.text_input('enter file name')
    #if st.button('save'):
     #   plt.savefig(name)
      #  st.write(f'Graph saved as {name}')
      
def flux_density_nu(nu, T):
    numerator = 2 * h * nu**3 / c**2
    denominator = np.exp(h * nu / (k * T)) - 1
    return numerator / denominator


def create_cloudy_sed(ryd_list,nuLnu_list,filename="my_sed.txt"):
    if len(ryd_list) != len(nuLnu_list):
        st.error("Energy list and flux list must have the same length.")
        return

    if len(ryd_list) == 0:
        st.error("Input lists are empty.")
        return

    combined = sorted(zip(ryd_list, nuLnu_list), key=lambda x: x[0])

    buffer = BytesIO()

    buffer.write(b"#freq(ryd)  nuLnu\n")

    for ryd, nuLnu in combined:
        line = f"{ryd:.6e}  {nuLnu:.6e}\n"
        buffer.write(line.encode("ascii"))

    file_content = buffer.getvalue()
    buffer.close()

    st.success("SED file created successfully.")
    st.write(f"Points written: {len(combined)}")
    st.write(
        f"Energy range: "
        f"{combined[0][0]:.4e} - {combined[-1][0]:.4e} Ryd"
    )

    st.download_button(
        label="Download SED file",
        data=file_content,
        file_name=filename,
        mime="text/plain",
    )

def get_region_a_data(m, mdot, alpha, f1=1.0, eta_E=0.06, r_in=50.0, num_points=500):

    r_ab_1, r_ab_2 = calculate_r_ab(alpha, m, mdot)

    r_ab = r_ab_2

    r_grid = np.linspace(r_in, r_ab, num_points)

    T_vals = temp_region_a(r_grid, alpha, m)

    n_vals = density_region_a(r_grid, alpha, m, mdot, f1, eta_E)

    return r_grid, T_vals, n_vals, r_ab

#-----------------------------------SECTION 4----------------------------------------------------------------------
#TAKE INPUTS
st.sidebar.markdown('# Input values')

m_bh = st.sidebar.number_input("Mass of the black hole (solar masses)", value=1e7,format='%e')
m_bh_kg = m_bh * m_sun_kg

# Calculate Schwarzschild radius
r_s = 2 * G * m_bh_kg / c ** 2

INNER_R_rs = st.sidebar.number_input("Value of ISCO in units of Schwarzschild radius (r_s)", value=3,format='%e')
INNER_R = INNER_R_rs * r_s
# Input for r_i in units of r_s
r_i_rs = st.sidebar.number_input("Value of cutoff r_i in units of Schwarzschild radius (r_s)", value=50,format='%e')
r_i = r_i_rs * r_s

# Input for r_o in units of r_s
r_o_rs = st.sidebar.number_input("Value of r_o in units of Schwarzschild radius (r_s)", value=1e4,format='%e')
r_o = r_o_rs * r_s

# Calculate mass accretion rate
def m_dotf(eddington_ratio,accretion_efficiency):
    return (eddington_ratio/accretion_efficiency) * (1.3e31 / c**2) * m_bh


choice=st.sidebar.selectbox('Define either ',['Eddington ratio and accretion efficiency','Accretion rate'])

if choice =='Accretion rate':
    mdot = st.sidebar.number_input("Accretion Rate in solar masses per year", format="%f", value=0.22960933114483387)
    m_dot=mdot*m_sun_kg/(31536000)
    
if choice =='Eddington ratio and accretion efficiency':
    st.sidebar.latex(r"\dot{M} = \frac {\epsilon} {\zeta} \frac {1.3 10^{31}}{c^2} M_{BH} \ ,where \ M_{BH} \ is \ in \ solar \ masses")
    eddington_ratio = st.sidebar.number_input(r"Eddington ratio ($\epsilon$)", value=1e-1, format="%e")
    accretion_efficiency = st.sidebar.number_input( r"Accretion efficiency ($\zeta$)", value=1e-1, format="%e")
    m_dot=m_dotf(eddington_ratio,accretion_efficiency)

# ------------------------------------------------------------
# Shakura-Sunyaev parameters
# ------------------------------------------------------------

f1 = st.sidebar.number_input(
    r"$f_1$",
    value=1.0,
    min_value=0.000001,
    format="%.6f"
)

eta_E = st.sidebar.number_input(
    r"$\eta_E$",
    value=0.06,
    min_value=0.000001,
    format="%.6f"
)

# Physical accretion rate: kg/s -> Msun/yr
m_dot_msun_yr = (
    m_dot * 31536000 / m_sun_kg
)

# Dimensionless accretion rate used in
# the Shakura-Sunyaev equations
mdot_ss = (m_dot_msun_yr / (f1 * (0.06 / eta_E) * 3.0e-8 * m_bh))
#------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------#

region_b_model_label = st.sidebar.selectbox(
    "Region (b) emission prescription",
    [
        "Homogeneous medium",
        "Exponentially stratified atmosphere",
    ],
    index=0,
)

region_b_model = (
    "homogeneous"
    if region_b_model_label == "Homogeneous medium"
    else "exponential"
)

# Add alpha input in sidebar inputs
alpha_val = st.sidebar.number_input("Viscosity parameter (α)", value=0.1, step=0.01)

angle_inclination = st.sidebar.number_input("Angle of inclination in degrees", value=0,format='%e')
cos_i = np.cos(np.radians(angle_inclination))
#m_dot = eddington_ratio*1.3e31*m_bh_kg/(0.1*(c**2)*m_sun_kg)
t_disk=(3*G*m_bh_kg*m_dot/(8*pi*sbc*(INNER_R**3)))**0.25

#DEBUGGING------------------------------------------------------------------------------------------------------------------------------
#st.write("T at 3 Rs  =", temp(3.0))
#st.write("T at 10 Rs =", temp(10.0))
#st.write("T at 30 Rs =", temp(30.0))
#st.write("T at 50 Rs =", temp(50.0))
#st.write("T at r_ab =", temp(r_ab))
#st.write("T at 100 Rs =", temp(100.0))

# ------------------------------------------------------------
# Calculate Shakura-Sunyaev boundary radii
# ------------------------------------------------------------

r_ab_inner, r_ab_outer = calculate_r_ab(
    alpha_val,
    m_bh,
    mdot_ss
)

r_bc_inner, r_bc_outer = calculate_r_bc(
    mdot_ss
)

# Physical outer roots in R/Rs units
r_ab = r_ab_outer
r_bc = r_bc_outer
#--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------#

st.subheader("Shakura–Sunyaev Disk Region Boundaries")

st.write( f"Disk truncation radius: " f"**{r_i_rs:.2f} R_S**")

st.write( f"Region (a) → (b): " f"**{r_ab:.2f} R_S**")

st.write( f"Region (b) → (c): " f"**{r_bc:.2f} R_S**")

st.write( f"Outer disk radius: " f"**{r_o_rs:.2f} R_S**")
#----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------#
st.subheader("Radial Regions")

if r_i_rs < r_ab:
    st.write( f"Region (a): " f"{r_i_rs:.2f} - {r_ab:.2f} R_S")

if r_ab < r_bc:
    st.write( f"Region (b): " f"{r_ab:.2f} - {r_bc:.2f} R_S")

if r_bc < r_o_rs:
    st.write( f"Region (c): " f"{r_bc:.2f} - {r_o_rs:.2f} R_S")
#--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------#

t_o = temp(r_o_rs)
t_i = temp(r_i_rs)
F1=k*t_o/h
F2=k*t_i/h
st.sidebar.subheader('Parameters')
st.sidebar.markdown(f"""
$\\dot{{M}}$ = {m_dot:.4e} $kg\\ s^{{-1}}$

$\\dot{{M}}$ = {m_dot*31557600/m_sun_kg:.4e} $M_{{\\odot}}\\ yr^{{-1}}$

$M_\\bullet$ = {m_bh_kg} kg

$R_s$ = {r_s:.4e} m

$R_i$ = {r_i:.4e} m

$R_o$ = {r_o:.4e} m

$T_i$ = {t_i:.4e} K

$T_o$ = {t_o:.4e} K

cos(i) = {cos_i}

F1 = {F1:e} Hz

F2 = {F2:e} Hz

F2/F1 = {F2/F1:e}
""")

#DEBUGGING---------------------------------------------------------------------------------------------------------
#st.write("DEBUG r_i/Rs =", r_i / r_s)
#st.write("DEBUG r_ab/Rs =", r_ab)
#st.write("DEBUG r_o/Rs =", r_o / r_s)
#st.write("DEBUG M =", m_bh)
#st.write("DEBUG mdot_edd =", m_dot_edd)
#st.write("DEBUG r_ab =", r_ab)
#st.write("DEBUG lookup key =", (m_bh, round(m_dot_edd, 2)))

# Display r_ab explicitly under Sidebar Parameters
st.sidebar.subheader('Parameters')
st.sidebar.metric(label="Region (a) Boundary ($r_{ab}$)", value=f"{r_ab:.2f} R_S")

#----------------------------------SECTION 5-----------------------------------------------------------------------

def the_R_vs_T_part(p):
    p += 1
    st.markdown('# Radius-Temperature Relationship')
    
    # Explicit banner highlighting r_ab
    st.info(f"**Region (a) Boundary Active:** $r_{{ab}} = {r_ab:.2f} \\, R_S$. Exact analytic scaling applied for $r \\le {r_ab:.2f} \\, R_S$; standard multi-temperature blackbody applied for $r > {r_ab:.2f} \\, R_S$.")

    radii = generate_pattern(r_o_rs)
    temperatures = [temp(i) for i in radii]

    dataset = pd.DataFrame({"radius in rs": radii, "temperatures": temperatures})

    # Plotting with boundary line
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(radii, temperatures, label="Disk T(r)", color="black", lw=2)
    
    # Red vertical line at r = r_ab
    ax.axvline(x=r_ab, color="crimson", linestyle="--", linewidth=1.5, label=f"$r_{{ab}} = {r_ab:.2f} \\, R_S$")
    
    # Region annotations on graph
    max_t = max(temperatures) if len(temperatures) > 0 else 1e6
    ax.text(r_ab * 0.3 if r_ab * 0.3 > 1 else 1.1, max_t * 0.3, "Region (a)", color="crimson", fontweight="bold")
    ax.text(r_ab * 2.0, max_t * 0.3, "Region (b/c)", color="navy", fontweight="bold")

    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel("Radius ($R_S$)")
    ax.set_ylabel("Temperature (K)")
    ax.grid(True, which="both", ls="--", alpha=0.5)
    ax.legend()

    st.pyplot(fig)
#---------------------------------------------------------------------------------------------------------
def the_region_a_part():
    st.markdown('# Region (a) Inner Disk Profiles (Shakura-Sunyaev)')
    
    col1, col2 = st.columns(2)
    with col1:
        alpha_val = st.number_input("Viscosity parameter (α)", value=0.1, step=0.01)
        f1_val = st.number_input("f1 parameter", value=1.0, step=0.1)
    with col2:
        eta_E_val = st.number_input("Radiative Efficiency (η_E)", value=0.06, step=0.01)
        r_in_val = st.number_input("Inner truncation radius (r_in in R_S)", value=1.01, min_value=1.001)

    # Compute data using sidebar mass (m_bh) and calculated accretion rate (m_dot)
    # convert m_dot back to Eddington/solar unit scale expected by lookup/Eq 14 if needed
    m_dot_edd = (m_dot * c**2) / (1.3e31 * m_bh)
    
    r_grid, T_vals, n_vals, r_ab = get_region_a_data(
        m=m_bh, 
        m_dot=m_dot_edd, 
        alpha=alpha_val, 
        f1=f1_val, 
        eta_E=eta_E_val, 
        r_in=r_in_val
    )

    st.info(rf"Transition Radius $r_{{s,ab}} = {r_ab:.2f} \, R_S$")
    
    # Render plots
    fig = plot_region_a(r_grid, T_vals, n_vals, r_ab)
    st.pyplot(fig)

#---------------------------------------------------------------------------------------------------------

def the_Frequency_vs_Luminosity_part2(p):
    global frequencies
    global luminosities
    global luminosities_a
    global luminosities_b
    global luminosities_c
    
    #creating a list of frequencies based on large or small data option
    p+=1
    col1,col2,col3 = st.columns([0.2,0.1,1])
    with col1:
        st.write("Large dataset")
    with col2:
        a=st.toggle(" ",value=True)
    with col3:
        st.write("Mindful subset of dataset")
    if a:
        frequencies1=sorted([10**n for n in range(1,23)]+ \
                       [3*10**n for n in range (0,22)]+ \
                           #list(np.linspace(1e-5*F1,100*F2,40))+ \
                           list(np.linspace(3e12, 4.3e14,20))+ \
                           list(np.linspace(4.3e14, 7.5e14,20))+ \
                           list(np.linspace(7.5e14, 3e16,20)))
        frequencies=list(dict.fromkeys(frequencies1))
    else:
        frequencies1=sorted([10**n for n in range(1,23)]+ \
                           [2*10**n for n in range (0,22)]+ \
                           [4*10**n for n in range (0,22)]+ \
                           [6*10**n for n in range (0,22)]+ \
                           [8*10**n for n in range (0,22)]+ \
                          # list(np.linspace(1e-5*F1,100*F2,40))+ \
                           list(np.linspace(3e12, 4.3e14,20))+ \
                           list(np.linspace(4.3e14, 7.5e14,20))+ \
                           list(np.linspace(7.5e14, 3e16,20)))
        frequencies=list(dict.fromkeys(frequencies1))
    #finding corresponding luminosity density for selected frequency list                      
    
    # Finding regional luminosity densities for each frequency

    # Initialise luminosity arrays
    luminosities = []
    luminosities_a = []
    luminosities_b = []
    luminosities_c = []

    # Calculate spectrum at each frequency
    for i in frequencies:

        components = luminosity2_components(i)

        # Extract numerical luminosities from the dictionary
        L_a = components["a"]
        L_b = components["b"]
        L_c = components["c"]

        # Store separate regional spectra
        luminosities_a.append(L_a)
        luminosities_b.append(L_b)
        luminosities_c.append(L_c)

        # Full disk spectrum (a + b + c)
        luminosities.append(L_a + L_b + L_c)


        # ============================================================
    # DIAGNOSTIC: REGION-WISE SPECTRAL LUMINOSITY
    # ============================================================

    with st.expander("Debug: Region-wise emissivity contributions"):

        if len(frequencies) > 0:

            diag_nu = st.selectbox(
                "Select frequency for diagnostic (Hz)",
                options=frequencies,
                index=len(frequencies) // 2,
                format_func=lambda x: f"{x:.4e} Hz",
                key="diagnostic_frequency",
            )

            # Calculate each region's contribution separately
            components = luminosity2_components(float(diag_nu))

            # Extract numerical values from dictionary
            L_a = components["a"]
            L_b = components["b"]
            L_c = components["c"]

            L_total = L_a + L_b + L_c
            
            st.write(f"Frequency = {diag_nu:.6e} Hz")

            st.write(f"Region (a): L_nu = {L_a:.6e} W/Hz")
            st.write(f"Region (b): L_nu = {L_b:.6e} W/Hz")
            st.write(f"Region (c): L_nu = {L_c:.6e} W/Hz")

            st.write(f"Sum of regions: {L_total:.6e} W/Hz")

            st.write(
                f"luminosity2(frequency): "
                f"{luminosity2(float(diag_nu)):.6e} W/Hz"
            )

            st.write("**Radial boundaries (in Schwarzschild radii)**")

            st.write(f"Inner radius: {r_i_rs:.6f} R_S")
            st.write(f"a/b boundary: {r_ab:.6f} R_S")
            st.write(f"b/c boundary: {r_bc:.6f} R_S")
            st.write(f"Outer radius: {r_o_rs:.6f} R_S")

        else:
            st.warning("No frequencies available for diagnostics.")

    
    # ============================================================
    # SPECTRUM REGION SELECTION
    # ============================================================

    spectrum_region = st.selectbox(
        "Select disk region for spectral plot:",
        [
            "Full disk (a + b + c)",
            "Region (a)",
            "Region (b)",
            "Region (c)",
        ],
        key="spectrum_region_selector",
    )

    # Select the luminosity array to display

    if spectrum_region == "Region (a)":
        plot_luminosities = luminosities_a

    elif spectrum_region == "Region (b)":
        plot_luminosities = luminosities_b

    elif spectrum_region == "Region (c)":
        plot_luminosities = luminosities_c

    else:
        plot_luminosities = luminosities

# --------------------------------------------------
# Convert frequency (Hz) to photon energy (keV)
        # --------------------------------------------------

        energies = [ h * v / (1.60217663e-19 * 1e3) for v in frequencies]

# Energy flux representation for the selected region

        plot_EL = [e * L for e, L in zip(energies, plot_luminosities)]

    # ============================================================
    # INTEGRATE SPECTRAL LUMINOSITY
    # ============================================================

    L = integrate_curve(
        frequencies,
        plot_luminosities,
        a=1e10,
        b=1e15
    )

def run(p):
    p += 1
    st.markdown('# Spectrum of Standard Accretion Disk')

    option_selected = st.selectbox(
        "Select Property :",
        [
            "Luminosity profile",
            "Temperature Profile",
            "Region (a) Inner Disk Profile",  # <-- Added option
        ],
        key="run_selectbox",
    )

    if option_selected == "Temperature Profile":
        p += 1
        the_R_vs_T_part(p)

    elif option_selected == "Luminosity profile":
        p += 1
        the_Frequency_vs_Luminosity_part2(p)

    elif option_selected == "Region (a) Inner Disk Profile":  # <-- Added handler
        p += 1
        the_region_a_part()


p = 1
run(p)

# --------------------------------------------------
# Writing formulas using LaTeX
# --------------------------------------------------

col1, col2 = st.columns([2, 1.5])

with col1:
    st.latex(r"\dot{M} = \frac{\epsilon}{\zeta} " r"\frac{1.3 \times 10^{31}}{c^2} " r"\frac{M_{\bullet}}{M_{\odot}}")

    st.latex(r"T(r)^4 = \left(\frac{3GM_{\bullet}\dot{M}}{8\pi\sigma}\right)" r"\left[\frac{1-\sqrt{\frac{r_{ISCO}}{r}}}{r^3}\right]" r"\quad K^4")

    st.latex(r"L_\nu = \frac{16\pi^2 h\nu^3}{c^2}\cos i" r"\int_{r_i}^{r_o}" r"\frac{r}{e^{\frac{h\nu}{kT(r)}}-1}\,dr" r"\quad W\,Hz^{-1}")

with col2:
    st.write(r"Where:")
    st.write(r"$\epsilon \rightarrow Eddington\ ratio$")
    st.write(r"$\zeta \rightarrow Accretion\ efficiency$")
    st.write(r"$M_{\bullet} \rightarrow Mass\ of\ black\ hole$")
    st.write(r"$\dot{M} \rightarrow Accretion\ rate$")
    st.write(r"$\sigma \rightarrow Stefan\text{-}Boltzmann\ constant$")
    st.write(r"$h \rightarrow Planck's\ constant$")

   # if st.checkbox(r"Derivation of $ \dot{M} $",value=False):
    #    st.latex(r"L = \zeta \dot{M} c^2")
    #    st.latex(r"L = \epsilon L_{Edd}")
    #    st.latex(r"\dot{M} = \frac{L}{\zeta c^2}")
    #    st.latex(r"\dot{M} = \frac{\epsilon L_{Edd}}{\zeta c^2}")
   #     st.latex(r" \dot{M} = \frac {\epsilon} {\zeta} \frac {1.3 \times 10^{31}}{c^2} \frac{M_{\bullet}}{M_{\odot}} ")    
    col1,col2 = st.columns([2,3])
    with col1:
        display_img("standard_disk.png", preview_width=400)
        
    with col2:
        display_img("AGN.png", preview_width=400)
    st.write("Schematic diagram by the creator of the app.(Not to scale)")
    #spectrum range :
    if st.checkbox('show spectrum'):
        data = {
        "Category":
            ["Radio",
            "Microwave",
            "Infrared",
            "Visible",
            "Ultraviolet",
            "X-ray",
            "Gamma-ray"],
        "Frequency Range (Hz)":
        [ "(-inf, 3e9)",
            "(3e9, 3e12)",
            "(3e12, 4.3e14)",
            "(4.3e14, 7.5e14)",
            "(7.5e14, 3e16)",
            "(3e16, 3e19)",
            "(3e19, inf)"],
        "Wavelength Range (m)":
        [ f"(above {c/3e9:.3e})",
            f"({c/3e9:.3e}, {c/3e12:.3e})",
            f"({c/3e12:.3e}, {c/4.3e14:.3e})",
            f"({c/4.3e14:.3e}, {c/7.5e14:.3e})",
            f"({c/7.5e14:.3e}, {c/3e16:.3e})",
            f"({c/3e16:.3e}, {c/3e19:.3e})",
            f"({c/3e19:.3e}, 0)"]}
        st.table(data)

    #integrating the luminosity density curve wuth respect to frequency to get Luminosity
    L_np=np.trapezoid(luminosities,frequencies)

    st.success(f"""
    Bolometric Luminosity 
    
    L = {L_np} Watts 
    
    L = {L_np*1e7} erg/s
    
    log10(L) = {np.log10(L_np)} [Watts] 
    
    log10(L) = {np.log10(L_np*1e7)} [erg/s]
    """)
    
    if st.checkbox("For custom range of frequency",value=True):
        #snipped net luminosity
        col1,col2,col3,col4,col5,col6 =st.columns([0.6,0.4,0.3,0.4,0.2,0.6])
        with col1:
            ""
            ""
            "Net luminosity from"
        with col2:
            x1=st.number_input("",value=FO1,format='%e')  
        with col3:
            ""
            ""
            "Hz to"
        with col4:
            x2=st.number_input("",value=FO2,format='%e') 
        with col5:
            ""
            ""
            "Hz"
        with col6:
            frequencies_snipped,luminosities_snipped = snip_data(frequencies, luminosities, x1, x2)
            L_snipped = integrate_curve(frequencies_snipped,luminosities_snipped,a=1e10,b=1e15)
            ""
            st.success(f"{L_snipped:.4e} Watts")
        #st.success(f"Average Luminosity density "+\
         #      r'$ \bar{L} =\frac{ {\int_{\nu_1}^{\nu_2}}{L_\nu} d\nu} {\nu_2-\nu_1} = $' +f" {L_snipped/(x2-x1):e} Watts/Hz")

    else:
        frequencies_snipped,luminosities_snipped = snip_data(frequencies, luminosities, 3e12, 4.3e14)
        L_IR = integrate_curve(frequencies_snipped,luminosities_snipped,a=1e10,b=1e15)

        frequencies_snipped,luminosities_snipped = snip_data(frequencies, luminosities, 4.3e14, 7.5e14)
        L_visible = integrate_curve(frequencies_snipped,luminosities_snipped,a=1e10,b=1e15)

        frequencies_snipped,luminosities_snipped = snip_data(frequencies, luminosities,7.5e14, 3e16)
        L_UV = integrate_curve(frequencies_snipped,luminosities_snipped,a=1e10,b=1e15)

        frequencies_snipped,luminosities_snipped = snip_data(frequencies, luminosities,3e16, 3e19)
        L_xray = integrate_curve(frequencies_snipped,luminosities_snipped,a=1e10,b=1e15)

        df=pd.DataFrame({"Range":["IR","Visible","UV","X-ray"],
                        "Frequency":['3e12 Hz to 4.3e14 Hz','4.3e14 Hz to 7.5e14 Hz','7.5e14 Hz to 3e16 Hz'," 3e16 Hz to 3e19 Hz"],
                         "Luminosity(watts)":[L_IR,L_visible,L_UV,L_xray]})
        # Convert float128 to float64 in DataFrame
        df['Luminosity(watts)'] = df['Luminosity(watts)'].astype(np.float64)
        df = df.applymap(lambda x: f'{x:.2e}' if isinstance(x, (int, float)) else x)

        st.table(df)

    #changing frequency to KeV and EL= frequency * luminosity density 
    energies=[h*v/(1.60217663e-19*1e3) for v in frequencies]
    
    
# ============================================================
# SPECTRUM REGION SELECTION
# ============================================================

spectrum_region = st.selectbox(
    "Select disk region for spectral plot:",
    [
        "Full disk (a + b + c)",
        "Region (a)",
        "Region (b)",
        "Region (c)",
    ],
    key="spectrum_region_selector",
)

if spectrum_region == "Region (a)":
    plot_luminosities = luminosities_a

elif spectrum_region == "Region (b)":
    plot_luminosities = luminosities_b

elif spectrum_region == "Region (c)":
    plot_luminosities = luminosities_c

else:
    plot_luminosities = luminosities

# Energy representation of the selected spectrum
    plot_EL = [e * L for e, L in zip(energies, plot_luminosities)]

    
    EL=[e*v for e,v in zip(luminosities,frequencies)]    
    
    
    # Storing values of r and t together in R_vs_T
    dataset=pd.DataFrame({"frequency":frequencies,"Luminosity":luminosities})    

    # Finding maximum and minimum temperatures
    try:
        lmax = max(luminosities)
        
    except:
        lmin, lmax = 'undetermined', 'undetermined'
    try:     
       # Finding r at maximum temperature
        f_lmax = dataset.loc[dataset['Luminosity'] == lmax, 'frequency'].values[0]
        #display maximum temprature
    except:
        st.warning('there is some issue in calculating error')

    st.header("SELECT OUTPUT FORMAT")
    opts=st.selectbox('',['cloudy default units','frequency vs nuLnu',\
                                      'Energy vs Energy flux','Energy vs flux',\
                                      'frequency vs Energy flux','cloudy continuum output(Å vs eV)'])
     


    if opts=='cloudy default units':
        xo=1e1
        xn=1e20
        yo=1e0
        yn=1e50
        
        nuLnu=[nu*L for nu,L in zip(frequencies,luminosities)]
                 
        freq_Ryd=[i/3.28984196e15 for  i in frequencies]
        nuLnu_cgs =[i*1e7 for i in nuLnu]
        
        plot_log_scale(frequencies, nuLnu_cgs,xo,xn,yo,yn,spectrumv=True, xlabel=r'$log(\nu) in Hz$',ylabel=r'$log(\nu L_{\nu})$ (erg/s)')
       
        create_cloudy_sed(freq_Ryd, nuLnu_cgs, filename="xex_mbh")        
        
        st.header("How to use as SED in Cloudy")
        col1,col2=st.columns([2,1])
        with col2:
            st.header("When using through Terminal")
            st.write("1. Download data file.")
            st.write("2. Remove end values where flux is 0, and starting points at extremely low freq")
            st.write("3. Add 3 or more stars to mark end of file ***")
        with col1:
            st.header("CloudyOnline:")
            st.write("Download the datafile and upload in the sidebar of CloudyOnline to use as SED")
            st.markdown("[CloudyOnline](https://cloudyonline.streamlit.app)")
        frequencies = np.array([float(f) for f in frequencies], dtype=float)    
        #frequencies_log=np.log10(frequencies)
        #"freq (Hz)":frequencies,"log(freq) (Hz)":frequencies_log,"log(freq) (Ryd)":np.log10(freq_Ryd),
        
        st.write("LINK TO ALL TOOLS AT THE BOTTOM OF THE PAGE")
        st.write("### DATAFILE")
        data={"freq (Ryd)":freq_Ryd,"nuLnu (erg/s)":nuLnu_cgs}    
        dataset=pd.DataFrame(data)
        dataset["nuLnu (erg/s)"] = dataset["nuLnu (erg/s)"].apply(lambda x: '{:.6e}'.format(x))
        #dataset["freq (Hz)"] = dataset["freq (Hz)"].apply(lambda x: '{:.2e}'.format(x))
        dataset["freq (Ryd)"] = dataset["freq (Ryd)"].apply(lambda x: '{:.6e}'.format(x))
        st.dataframe(dataset, use_container_width=True)
       
        
       
    if opts=='frequency vs nuLnu':
        xo=1e1
        xn=1e20
        yo=1e12 
        yn=1e46
       
        st.latex(r'\LARGE{\underline{\bold{L_\nu \ vs \  \nu}}}')
        nuLnu_plot = [nu * L for nu, L in zip(frequencies, plot_luminosities)]
        plot_log_scale(frequencies, nuLnu_plot, xo, xn, yo, yn, spectrumv=True, xlabel=r'$log(\nu) \ in \ Hz$', ylabel=r'${\nu}log(L_{\nu}) \ in \ W $')

        st.info(r'Max $ L_\nu $ = ' + f'{lmax:e} '+ r' $W m^{-2} Hz^{-1}$' + f'observed in {spectrum_category(f_lmax)} region at ' +r'$ \nu $'+ f" = {f_lmax:.1e} Hz")

        data={"frequencies (Hz)":frequencies,"nuLnu watts":nuLnu}
        dataset=pd.DataFrame(data)
        for column in dataset.columns:
            dataset[column] = dataset[column].apply(lambda x: '{:.2e}'.format(x))
        st.dataframe(dataset, use_container_width=True)            

        st.markdown('''<hr style="
                border: 0;
                border-top: 3px double white;
                background: white;
                margin: 20px 0;" />''', unsafe_allow_html=True)

    if opts=='Energy vs Energy flux':
        st.latex(r'\LARGE{\underline{\bold{EL_E \ vs \ E}}}')
        xo=h*1e0/(1.60217663e-19*1e3)
        xn=h*1e24/(1.60217663e-19*1e3)
        yo=1e-4
        yn=1e50
        plot_log_scale(energies, plot_EL, xo, xn, yo, yn, spectrume=True, xlabel='log(E) in KeV', ylabel=r'$log(EL_E) \ in \ W $')

        data={"Energy (keV)":energies,"energy flux (W)":EL}
        dataset=pd.DataFrame(data)
        for column in dataset.columns:
            dataset[column] = dataset[column].apply(lambda x: '{:.2e}'.format(x))
        st.dataframe(dataset, use_container_width=True)

        st.markdown('''<hr style="
            border: 0;
            border-top: 3px double white;
            background: white;
            margin: 20px 0;" />''', unsafe_allow_html=True)

    if opts=='Energy vs flux':

        
        st.latex(r"F_E =\frac {L_E}{4 \pi d^2} \ where \ d \ is \ in \ meters")
        
        dpsc=st.number_input('enter distance from source in parsecs',value=2.22e3,format='%e')
        d=dpsc*3.0856776e16 #changing distance to m
        
        cgs=st.checkbox('cgs unit',value=True)
        EFE=[i/(4*pi*d**2) for i in plot_EL]
        if cgs:
            xo=1e-17
            xn=1e16
            yo=1e-40
            yn=1e2
            EFE_cgs=[i*1e3 for i in EFE]
            energies_eV=[i*1e3 for i in energies]
            plot_log_scale(energies_eV, EFE_cgs,xo,xn,yo,yn,spectrume=True, xlabel='log(E) in eV',ylabel=r'$log(EF_E) \ in \ erg \ s^{-1} \ cm^{-2} $')
            data={"Energy (eV)":energies_eV,"Flux (erg/(s cm^2))":EFE_cgs}
            dataset=pd.DataFrame(data)
            for column in dataset.columns:
                dataset[column] = dataset[column].apply(lambda x: '{:.2e}'.format(x))
            st.dataframe(dataset, use_container_width=True)

        if cgs==False:
            xo=1e-20
            xn=1e13
            yo=1e-40
            yn=1e2
            plot_log_scale(energies, EFE,xo,xn,yo,yn,spectrume=True, xlabel='log(E) in KeV',ylabel=r'$log(EF_E) \ in \ J \ s^{-1} \ m^{-2} $')
            data={"Energy (keV)":energies,"Flux (J/(s m^2))":EFE}
            dataset=pd.DataFrame(data)
            for column in dataset.columns:
                dataset[column] = dataset[column].apply(lambda x: '{:.2e}'.format(x))
            st.dataframe(dataset, use_container_width=True)

        st.markdown('''<hr style="
                border: 0;
                border-top: 3px double white;
                background: white;
                margin: 20px 0;" />''', unsafe_allow_html=True)

    
    if opts=='frequency vs Energy flux':
        xo=1e6
        xn=1e20
        yo=1e-30
        yn=1e-9
        st.latex(r"\nu F_\nu =\nu \frac {L_\nu}{4 \pi d^2} \ where \ d \ is \ in \ meters")
        dpsc=st.number_input('enter distance from source in parsecs',value=1620.3e6,format='%e')
        d=dpsc*3.0856776e16            
        nuFnu = [nu * L / (4 * pi * d**2) for nu, L in zip(frequencies, plot_luminosities)]
        plot_log_scale(frequencies, nuFnu,xo,xn,yo,yn,spectrumv=True, xlabel=r'$log(\nu) in Hz$',ylabel=r'$log(\nu L_{\nu}) (watts) $')

        if st.checkbox("View data(Hz vs watts)",key="data g4"):
            data={r"frequencies (Hz)":frequencies,r"$\nu F_{\nu} (W)":nuFnu}
            
            dataset=pd.DataFrame(data)
            for column in dataset.columns:
                dataset[column] = dataset[column].apply(lambda x: '{:.2e}'.format(x))
            
            st.dataframe(dataset, use_container_width=True)

        if st.checkbox("View data (Ryd vs erg/s)",key="data g5",value=True):
            
            freq_Ryd=[i/3.28984196e15 for  i in frequencies]
            nuLnu_cgs =[i*1e3 for i in nuLnu_plot]
            data={r"frequencies (Hz)":freq_Ryd,r"$\nu F_{\nu} erg/s":nuFnu_cgs}
            
            dataset=pd.DataFrame(data)
            for column in dataset.columns:
                dataset[column] = dataset[column].apply(lambda x: '{:.2e}'.format(x))
            
            st.dataframe(dataset, use_container_width=True)


#---------------------------------------------------------------------------------------------------------       
#--------------------------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------------------------
# conversion calculator 
#--------------------------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------------------------
converter = st.checkbox("Conversion calculator", value= False)
if converter :
    conversion_to_si = {
        # Frequency units to Hertz (Hz)
        "Hertz (Hz)": 1,
        "Kilohertz (kHz)": 1e3,
        "Megahertz (MHz)": 1e6,
        "Gigahertz (GHz)": 1e9,
        
        # Wavelength units to Meters (m)
        "Meters (m)": 1,
        "Centimeters (cm)": 0.01,
        "Nanometers (nm)": 1e-9,
        "Picometers (pm)": 1e-12,
        "Ångström (Å)": 1e-10,
        
        # Energy units to Joules (J)
        "Joules (J)" : 1,
        "Ergs (Erg)": 1e-7,
        "Electron Volts (eV)": 1.60218e-19,
        "Kiloelectron Volts (keV)": 1.60218e-16, 
    }


    # Categories
    frequency_units = list(conversion_to_si.keys())[:4]
    wavelength_units = list(conversion_to_si.keys())[4:9]
    energy_units = list(conversion_to_si.keys())[9:]

    # Input for value and units
    col1, col2, col3, col4 = st.columns(4)

    #taking input value and unit
    with col1:
        input_value = st.number_input("Input Value:", format="%e")
    with col2:
        input_unit = st.selectbox("Input Unit:", list(conversion_to_si.keys()))

    #changing input value si version of input unit
    if input_unit in frequency_units:
        si_input="Hz"
        output = input_value*conversion_to_si.get(input_unit)
    elif input_unit in wavelength_units:
        si_input="m"
        output = input_value*conversion_to_si.get(input_unit)
    elif input_unit in energy_units:
        si_input="J"
        output = input_value*conversion_to_si.get(input_unit)

    #selecting output unit
    with col4:
        output_unit = st.selectbox("Output Unit:", list(conversion_to_si.keys()))

    #changing to output unit 
    if output_unit in frequency_units:
        if input_unit in frequency_units:
            output = output / conversion_to_si.get(output_unit)

        elif input_unit in wavelength_units:
            output = (c/output) / conversion_to_si.get(output_unit)

        elif input_unit in energy_units:
            output = (output/h) / conversion_to_si.get(output_unit)

    if output_unit in wavelength_units:
        if input_unit in frequency_units:
            output = (c/output) / conversion_to_si.get(output_unit)

        elif input_unit in wavelength_units:
            output = (output) / conversion_to_si.get(output_unit)

        elif input_unit in energy_units:
            output = (h*c/output) / conversion_to_si.get(output_unit)

    if output_unit in energy_units:
        if input_unit in frequency_units:
            output = (h*output) / conversion_to_si.get(output_unit)

        elif input_unit in wavelength_units:
            output = (h*c/output) / conversion_to_si.get(output_unit)

        elif input_unit in energy_units:
            output = (output) / conversion_to_si.get(output_unit)

    #display output
    with col3:
        st.success(f'output value :s {output:.2e}')
st.markdown('''<hr style="
                    border: 0;
                    border-top: 3px double white;
                    background: white;
                    margin: 20px 0;" />''', unsafe_allow_html=True)
#--------------------------------------------------------------------------------------------------------
#--------------------------------------------------------------------------------------------------------
#By line
st.markdown("""
<div style='text-align: centre ;'>
    <p><strong>By Pranjal Sharma</strong></p>
    <p><strong>Under the guidance of Dr. C. Konar</strong></p>
</div>
""", unsafe_allow_html=True)

st.markdown('''<hr style="
                    border: 0;
                    border-top: 3px double white;
                    background: white;
                    margin: 20px 0;" />''', unsafe_allow_html=True)

#--------------------------------------------------------------------------------------------------------
st.markdown("---")
st.subheader("My Scientific Tools:")

apps = [
    {"name": "Cloudy Online", "url": "https://cloudyonline.streamlit.app/", "desc": "Online interface for Cloudy spectral synthesis."},
    {"name": "Cloudy Interpreter", "url": "https://cloudy-output-interpreter.streamlit.app/", "desc": "Analyze and visualize Cloudy output files."},
    {"name": "Accretion Disk Sim", "url": "https://accretion-disk-spectrum.streamlit.app/", "desc": "Standard accretion disk spectrum simulator."},
    {"name": "Dark Matter Estimator", "url": "https://darkmatter.streamlit.app/", "desc": "Rotation curves and dark matter halo estimation."},
    {"name": "GraphAway", "url": "https://graphaway.streamlit.app/", "desc": "Advanced plotting and graphing tool for researchers."}
]

cols = st.columns(3)
for i, app in enumerate(apps):
    with cols[i % 3]:
        st.markdown(f"#### [{app['name']}]({app['url']})")
        st.caption(app['desc'])
        st.markdown("---")
#--------------------------------------------------------------------------------------------------------

updt=st.checkbox("Update details")
if updt:
    st.markdown("""
    version 17: added downloadable file to use in CloudyOnline
    
    version 16: added instructions to use it in cloudy 
    
    version 15: added cloudy friendly data setup option 
    
    version 14: changed to multiple graph select box, removed the option to check slope, now need to define
                x and y range in plotlogscale itself, bg colour selected based on spectrumv or spectrume
                
    version 13: Using symbols to show parameters + added m_dot equation + removed extra work  
    
    version 12: improved string format and changed input frequency pattern, corrected snipped integration 
    
    version 11: added conversion calculator + custom freq selection while calculating net luminosity 
    
    version 10: added snipped luminosity 
    
    version 9: added angle of inclination 
    
    version 8: added EF_E vs E graph by taking input of d and cgs option in EFE 
    
    version 7: added EL_E vs E graph and scaling + grid option 
    
    version 6: added spectrum range colours
    
    """)
