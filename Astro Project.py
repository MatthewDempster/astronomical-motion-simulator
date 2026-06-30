import numpy as np
import matplotlib.pyplot as plt
import math


#------------------------- Define constants -------------------------

AU = 1.495978707e11      
day = 86400              
year = 365.25 * day      
G = 6.6743e-11            

# Masses of the Sun and planets
m_sun = 1.989e30
m_mercury = 3.30103e23
m_venus = 4.86731e24
m_earth = 5.97217e24
m_mars = 6.41691e23
m_jupiter = 1.898125e27
m_saturn = 5.68317e26
m_uranus = 8.68099e25
m_neptune = 1.024092e26
m_snp = m_earth

# Distances from the Sun
d_mercury = 0.39 * AU
d_venus = 0.72 * AU
d_earth = AU
d_mars = 1.52 * AU
d_jupiter = 5.2 * AU
d_saturn = 9.54 * AU
d_uranus = 19.2 * AU
d_neptune = 30.06 * AU
d_snp = (0.4 + 6562/25000)*AU

#timestep
dt = day
maxt = 5 * year

#------------------------- Velocity function -------------------------

def v(r):
    return math.sqrt((G * m_sun) / r)

# --------------------------- make asteroid  ---------------------------

d_asteroid = 2.8 * AU
m_asteroid = 0.95e21

#------------------------- Create arrays of data -------------------------

# distances = np.array([0.0, d_mercury, d_venus, d_earth, d_mars, d_jupiter, d_saturn, d_uranus, d_neptune, d_asteroid])
# masses = np.array([m_sun, m_mercury, m_venus, m_earth, m_mars, m_jupiter, m_saturn, m_uranus, m_neptune, m_asteroid])
# x = np.zeros(len(masses))  
# y = np.array([0.0, d_mercury, d_venus, d_earth, d_mars, d_jupiter, d_saturn, d_uranus, d_neptune, d_asteroid])
# vx = np.array([0.0, v(d_mercury), v(d_venus), v(d_earth), v(d_mars), v(d_jupiter), v(d_saturn), v(d_uranus), v(d_neptune), v(d_asteroid)])
# vy = np.zeros(len(masses))
# names = ['The Sun', 'Mercury', 'Venus', 'Earth', 'Mars', 'Jupiter', 'Saturn', 'Uranus', 'Neptune', 'Asteroid']
# colors = ['yellow', 'gray', 'orange', 'deepskyblue', 'orangered', 'bisque', 'darkorange', 'dodgerblue', 'royalblue', 'gray']


distances = np.array([0.0, d_mercury, d_venus, d_earth, d_mars])
masses = np.array([m_sun, m_mercury, m_venus, m_earth, m_mars])
x = np.zeros(len(masses))  
y = np.array([0.0, d_mercury, d_venus, d_earth, d_mars])
vx = np.array([0.0, v(d_mercury), v(d_venus), v(d_earth), v(d_mars)])
vy = np.zeros(len(masses))
names = ['The Sun', 'Mercury', 'Venus', 'Earth', 'Mars']
colors = ['yellow', 'gray', 'orange', 'deepskyblue', 'orangered']

#------------------------- Collision detection -------------------------

 
def check_collisions(x, y, names, dt, step):
    n = len(names)
    collision_radius = 1e10  
    collision_occurred = False  

    for i in range(n):
        for j in range(n):
            if i!=j:
                
                dx = x[i] - x[j]
                dy = y[i] - y[j]
                r = math.sqrt(dx**2 + dy**2)
    
                if r < collision_radius:
                    t_days = step * dt / 86400
                    print(f"Collision detected between {names[i]} and {names[j]} at time = {t_days:.2f} days")
                    collision_occurred = True  

    return collision_occurred

#------------------------- Acceleration function -------------------------

def acceleration(x, y, masses):
    n = len(masses)
    ax = np.zeros(n)
    ay = np.zeros(n)
    for i in range(n):  # body feeling the force
        for j in range(n):  # body causing the force
            if i != j:  
                rx = x[j] - x[i]
                ry = y[j] - y[i]
                r = math.sqrt(rx**2 + ry**2)
                a = G * masses[j] / r**3
                ax[i] += a * rx
                ay[i] += a * ry
    return ax, ay

#------------------------- Runge-Kutta timestep function -------------------------

def RK(masses, x, y, vx, vy, dt, maxt):
   
    t = np.arange(0, maxt, dt)
    n = len(masses)

    x_data = np.zeros((n, len(t)))
    y_data = np.zeros((n, len(t)))
    x_data[:, 0] = x
    y_data[:, 0] = y
   
    # px_total = np.sum(masses * vx)  # Compute momentum of all bodies
    # py_total = np.sum(masses * vy)
   
    # vx[0] = -px_total / m_sun  # Adjust suns initial velocity to counter momentum of planets
    # vy[0] = -py_total / m_sun

    # Kinetic energy 
    asteroid_index = names.index('Venus')
    KE_asteroid = []


    for k in range(len(t) - 1):
       
        day = (k + 1)
        year = int(day // 365)
       
        #k1
        k1vx, k1vy = acceleration(x, y, masses)
        k1x = vx
        k1y = vy

        #k2
        k2vx, k2vy = acceleration(x + 0.5 * dt * k1x , y + 0.5 * dt * k1y, masses)
        k2x = (vx + 0.5 * dt * k1vx)
        k2y = (vy + 0.5 * dt * k1vy)
       
        #k3
        k3vx, k3vy = acceleration(x + 0.5 * dt * k2x, y + 0.5 * dt * k2y, masses)
        k3x = (vx + 0.5 * dt * k2vx)
        k3y = (vy + 0.5 * dt * k2vy)

        #k4
        k4vx, k4vy = acceleration(x + dt * k3x, y + dt * k3y, masses)
        k4x = (vx + dt * k3vx)
        k4y = (vy + dt * k3vy)

        x = x + (k1x + 2*k2x + 2*k3x + k4x) * dt / 6
        y = y + (k1y + 2*k2y + 2*k3y + k4y)* dt / 6
        vx = vx + (k1vx + 2*k2vx + 2*k3vx + k4vx) * dt / 6
        vy = vy + (k1vy + 2*k2vy + 2*k3vy + k4vy) * dt / 6

        x_data[:, k+1] = x
        y_data[:, k+1] = y

        # Kinetic energy 
       
        v_asteroid = math.sqrt(vx[asteroid_index]**2 + vy[asteroid_index]**2)
        KE = 0.5 * masses[asteroid_index] * v_asteroid**2
        KE_asteroid.append(KE)
        time_days = np.arange(len(KE_asteroid)) 
       
        # Check for collisons
        collision_occurred = check_collisions(x, y, names, dt, k)
       
        if collision_occurred:  
            print("Stopping simulation due to collision.")
            x_data = x_data[:, :k+2]  
            y_data = y_data[:, :k+2]  
            break  

        
        x[0] = 0.0  # Sationary Sun
        y[0] = 0.0
        vx[0] = 0.0
        vy[0] = 0.0
        
        # Animation plot
        
        plt.figure(figsize=(8,8))
        plt.style.use('dark_background')
        plt.ion()
       
        for i in range(len(masses)):
            x_plot = x_data[i, :k+1] / AU
            y_plot = y_data[i, :k+1] / AU
        
            if i == 0:
                plt.plot(x_plot[-1], y_plot[-1], 'o', color=colors[i], markersize=14, label=names[i])
            else:
                plt.plot(x_plot, y_plot, linestyle='--', linewidth=1, alpha=0.6, color=colors[i])
                plt.plot(x_plot[-1], y_plot[-1], 'o', color=colors[i], markersize=6, label=names[i])

 
        plt.xlabel('x (AU)')
        plt.ylabel('y (AU)')
        plt.title(f'Solar System Simulation (RK simulation) | Year: {year} Day: {day}', fontsize=14)
        plt.axis('equal')
        plt.grid(True, linestyle=':', alpha=0.3)
        plt.legend(loc='upper left', frameon=False)
        plt.tight_layout()
        plt.pause(0.001)
        plt.clf()  

    # Kinetic energy plot
   
    plt.plot(time_days, KE_asteroid)
    plt.xlabel('Time (days)')
    plt.ylabel('Kinetic Energy of Asteroid (J)')
    plt.title('Asteroid Kinetic Energy vs Time')
    plt.grid(True)
    plt.show()


    # orbital trajectory plot
   
    # plt.figure(figsize=(8,8))
    # plt.style.use('dark_background')
   
    # for i in range(len(masses)):
    #     x_plot = x_data[i] / AU
    #     y_plot = y_data[i] / AU
       
    #     if i == 0:  # Sun
    #         plt.plot(x_plot, y_plot,'o', color=colors[i], markersize=14, label=names[i])
    #     else:  # planets
    #         plt.plot(x_plot, y_plot, '--', color=colors[i], linewidth=1, alpha=0.6)
    #         plt.plot(x_plot[-1], y_plot[-1], 'o', color=colors[i], markersize=6, label=names[i])

    # plt.xlabel('x (AU)')
    # plt.ylabel('y (AU)')
    # plt.title(f'Solar System Simulation (RK simulation) | Year: {year} ', fontsize=14)
    # plt.axis('equal')
    # plt.grid(True, linestyle=':', alpha=0.3)
    # plt.legend(loc='upper left', frameon=False)
    # plt.tight_layout()
    # plt.xlim(-5.5,5.5)
    # plt.ylim(-5.5,5.5)
    # plt.show()

    return x_data, y_data

#------------------------- Orbital Period Estimation -------------------------


def estimated_orbital_periods(x_data, dt, names):
    RK_periods = []
    std_error = []
    num_bodies, num_steps = x_data.shape

    for i in range(1, num_bodies):  # skip the Sun
        crossings = []
       
        #  when x crosses 0
        for j in range(1, num_steps):
            if x_data[i, j-1] * x_data[i, j] < 0:  # sign change
                t_cross = j * dt / day
                crossings.append(t_cross)
 
        # orbital periods between crossings
        if len(crossings) > 2 :
            crossings_odd = crossings[1::2]
            for k, item in enumerate(crossings_odd):
                crossings_odd[k] = item/(k+1)
                
            mean_period = np.mean(crossings_odd)
            RK_periods.append(mean_period)
            
            std_dev = np.std(crossings_odd)
            std_error_value = std_dev / np.sqrt(len(crossings_odd))
            std_error.append(std_error_value)
            
        else:
            RK_periods.append(None)
            std_error.append(None)

    return RK_periods, std_error

def actual_orbital_periods(distances, names,x_data):
    actual_periods = []
    n_bodies = len(x_data)
    for i in range(1, n_bodies):
        t_seconds = 2 * math.pi * math.sqrt((distances[i] ** 3) / (G * m_sun))
        t_years = t_seconds / day
        actual_periods.append(t_years)
    return actual_periods


#------------------------- Run simulation and print orbital periods -------------------------

x_data, y_data = RK(masses, x, y, vx, vy, dt, maxt)
RK_periods, std_error = estimated_orbital_periods(x_data, dt, names)

for i in range(1, len(names)):
    if RK_periods[i-1] is not None:
        print(f"{names[i]}: {RK_periods[i-1]:.2f} ± {std_error[i-1]:.2f} days")
    else:
        print(f"{names[i]}: Not enough orbits completed")
        
# print('\n'+'Expected Orbital Periods from Keplers third Law:''\n')
# for i in range(1, len(names)):
#     print(names[i], ':', format(actual_orbital_periods[i-1], '.2f'), 'Earth days')
