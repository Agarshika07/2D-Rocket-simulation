# 2D-Rocket-simulation
A simple 2D rocket flight simulator in C using RK4 integration. Models gravity, atmospheric drag, thrust, mass depletion, and pitch control. Outputs trajectory, velocity, and fuel usage over time. Useful for learning basic physics-based simulation and numerical methods.


```c
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* If M_PI isn't provided by math.h on your compiler, define it */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef struct {
    double x, y;    /* position (m) */
    double vx, vy;  /* velocity (m/s) */
    double m;       /* mass (kg) */
} State;

typedef struct {
    double ax, ay;  /* acceleration (m/s^2) */
} Accel;

/* constants */
const double g0 = 9.80665;    /* sea-level gravitational acceleration (m/s^2) */
const double rho0 = 1.225;    /* sea-level air density (kg/m^3) */
const double H = 8500.0;      /* scale height (m) */
const double Re = 6371000.0;  /* Earth radius (m) */

/* aerodynamic drag magnitude */
double drag_force(double rho, double v, double Cd, double A){
    return 0.5 * rho * v * v * Cd * A;
}

Accel accel_from_state(const State *s, double thrust, double Isp, double Cd, double A, double pitch_rad) {
    double h = s->y;
    if (h < 0.0) h = 0.0;
    double rho = rho0 * exp(-h / H);

    double vx = s->vx;
    double vy = s->vy;
    double v = sqrt(vx*vx + vy*vy);

    double drag = (v > 0.0) ? drag_force(rho, v, Cd, A) : 0.0;

    /* drag components (force, N) */
    double drag_x = 0.0, drag_y = 0.0;
    if (v > 1e-12) {
        drag_x = -drag * (vx / v);
        drag_y = -drag * (vy / v);
    }

    /* thrust components (N) */
    double Tx = thrust * cos(pitch_rad);
    double Ty = thrust * sin(pitch_rad);

    /* local gravity (approx) */
    double g_local = g0 * pow(Re / (Re + h), 2.0);

    Accel a;
    a.ax = (Tx + drag_x) / s->m;
    a.ay = (Ty + drag_y) / s->m - g_local;
    return a;
}

/* single RK4 step updating the state s in-place */
void rk4_step(State *s, double dt, double thrust, double Isp, double Cd, double A, double pitch_rad) {
    State k1, k2, k3, k4;
    State tmp;
    Accel a;

    /* k1 */
    a = accel_from_state(s, thrust, Isp, Cd, A, pitch_rad);
    k1.x  = s->vx;
    k1.y  = s->vy;
    k1.vx = a.ax;
    k1.vy = a.ay;
    /* mass derivative: dm/dt = -thrust / (Isp * g0) when thrust>0 */
    k1.m  = (thrust > 0.0) ? -(thrust / (Isp * g0)) : 0.0;

    /* k2: evaluate at s + dt/2 * k1 */
    tmp.x  = s->x  + 0.5 * dt * k1.x;
    tmp.y  = s->y  + 0.5 * dt * k1.y;
    tmp.vx = s->vx + 0.5 * dt * k1.vx;
    tmp.vy = s->vy + 0.5 * dt * k1.vy;
    tmp.m  = s->m  + 0.5 * dt * k1.m;
    a = accel_from_state(&tmp, thrust, Isp, Cd, A, pitch_rad);
    k2.x  = tmp.vx;
    k2.y  = tmp.vy;
    k2.vx = a.ax;
    k2.vy = a.ay;
    k2.m  = (thrust > 0.0) ? -(thrust / (Isp * g0)) : 0.0;

    /* k3: evaluate at s + dt/2 * k2 */
    tmp.x  = s->x  + 0.5 * dt * k2.x;
    tmp.y  = s->y  + 0.5 * dt * k2.y;
    tmp.vx = s->vx + 0.5 * dt * k2.vx;
    tmp.vy = s->vy + 0.5 * dt * k2.vy;
    tmp.m  = s->m  + 0.5 * dt * k2.m;
    a = accel_from_state(&tmp, thrust, Isp, Cd, A, pitch_rad);
    k3.x  = tmp.vx;
    k3.y  = tmp.vy;
    k3.vx = a.ax;
    k3.vy = a.ay;
    k3.m  = (thrust > 0.0) ? -(thrust / (Isp * g0)) : 0.0;

    /* k4: evaluate at s + dt * k3 */
    tmp.x  = s->x  + dt * k3.x;
    tmp.y  = s->y  + dt * k3.y;
    tmp.vx = s->vx + dt * k3.vx;
    tmp.vy = s->vy + dt * k3.vy;
    tmp.m  = s->m  + dt * k3.m;
    a = accel_from_state(&tmp, thrust, Isp, Cd, A, pitch_rad);
    k4.x  = tmp.vx;
    k4.y  = tmp.vy;
    k4.vx = a.ax;
    k4.vy = a.ay;
    k4.m  = (thrust > 0.0) ? -(thrust / (Isp * g0)) : 0.0;

    /* combine to advance state */
    s->x  += dt * (k1.x  + 2.0*k2.x  + 2.0*k3.x  + k4.x ) / 6.0;
    s->y  += dt * (k1.y  + 2.0*k2.y  + 2.0*k3.y  + k4.y ) / 6.0;
    s->vx += dt * (k1.vx + 2.0*k2.vx + 2.0*k3.vx + k4.vx) / 6.0;
    s->vy += dt * (k1.vy + 2.0*k2.vy + 2.0*k3.vy + k4.vy) / 6.0;
    s->m  += dt * (k1.m  + 2.0*k2.m  + 2.0*k3.m  + k4.m ) / 6.0;
}

/* simple run */
int main(void) {
    /* rocket parameters */
    double thrust0    = 200000.0;   /* N */
    double Isp        = 320.0;      /* s */
    double Cd         = 0.5;        /* drag coefficient */
    double A          = 1.5;        /* reference area (m^2) */
    double m0         = 20000.0;    /* initial mass (kg) */
    double mdry       = 5000.0;     /* dry mass (kg) */
    double burn_time  = 150.0;      /* burn time (s) */
    double dt         = 0.1;        /* time step (s) */

    double t = 0.0;
    int step = 0;

    State s = {0.0, 0.0, 0.0, 0.0, m0};

    printf("# t x(m) y(m) vx(m/s) vy(m/s) m(kg) thrust(N) pitch_deg\n");

    /* run until a limit */
    while (t < 1000.0 && s.y >= -1000.0 && step < 200000) {
        /* simple pitch schedule: vertical for first 10s, then gradual gravity turn */
        double pitch_deg;
        if (t < 10.0) pitch_deg = 90.0;
        else {
            double frac = fmin(1.0, (t - 10.0) / 200.0);
            pitch_deg = 90.0 * (1.0 - frac);
        }
        double pitch = pitch_deg * M_PI / 180.0;

        double thrust = (t <= burn_time && s.m > mdry) ? thrust0 : 0.0;

        /* perform RK4 step */
        rk4_step(&s, dt, thrust, Isp, Cd, A, pitch);

        /* enforce dry mass */
        if (s.m < mdry) s.m = mdry;

        /* print every 1.0 s (approx) */
        if (step % (int)round(1.0 / dt) == 0) {
            printf("%.1f %.3f %.3f %.3f %.3f %.2f %.1f %.1f\n",
                   t, s.x, s.y, s.vx, s.vy, s.m, thrust, pitch_deg);
        }

        /* advance time */
        t += dt;
        step++;

        /* stop if it crashed deeply */
        if (s.y < -1000.0) break;
    }

    return 0;
}
```
