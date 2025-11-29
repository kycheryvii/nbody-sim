#include <stdio.h>
#include <math.h>

typedef struct {
    double x, y;
    double vx, vy;
    double m;
} Body;

// 1. Ускорения для всех тел
void compute_accel_all(const Body* bodies, int n, double G,
    double* ax, double* ay)
{
    for (int i = 0; i < n; ++i) {
        ax[i] = 0.0;
        ay[i] = 0.0;
    }

    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            double dx = bodies[j].x - bodies[i].x;
            double dy = bodies[j].y - bodies[i].y;
            double r2 = dx * dx + dy * dy;
            double r = sqrt(r2);
            if (r < 1e-6) continue;

            double F = G * bodies[i].m * bodies[j].m / r2;
            double Fx = F * dx / r;
            double Fy = F * dy / r;

            ax[i] += Fx / bodies[i].m;
            ay[i] += Fy / bodies[i].m;
            ax[j] += -Fx / bodies[j].m;
            ay[j] += -Fy / bodies[j].m;
        }
    }
}

// 2. Шаг RK4 для N тел (n <= 10)
void step_rk4_n_bodies(Body* bodies, int n, double G, double dt)
{
    Body y[10];
    Body tmp[10];

    double ax[10], ay[10];
    double k1_x[10], k1_y[10], k1_vx[10], k1_vy[10];
    double k2_x[10], k2_y[10], k2_vx[10], k2_vy[10];
    double k3_x[10], k3_y[10], k3_vx[10], k3_vy[10];
    double k4_x[10], k4_y[10], k4_vx[10], k4_vy[10];

    // исходное состояние
    for (int i = 0; i < n; ++i)
        y[i] = bodies[i];

    // k1
    compute_accel_all(y, n, G, ax, ay);
    for (int i = 0; i < n; ++i) {
        k1_x[i] = y[i].vx;
        k1_y[i] = y[i].vy;
        k1_vx[i] = ax[i];
        k1_vy[i] = ay[i];
    }

    // k2
    for (int i = 0; i < n; ++i) {
        tmp[i] = y[i];
        tmp[i].x += 0.5 * dt * k1_x[i];
        tmp[i].y += 0.5 * dt * k1_y[i];
        tmp[i].vx += 0.5 * dt * k1_vx[i];
        tmp[i].vy += 0.5 * dt * k1_vy[i];
    }
    compute_accel_all(tmp, n, G, ax, ay);
    for (int i = 0; i < n; ++i) {
        k2_x[i] = tmp[i].vx;
        k2_y[i] = tmp[i].vy;
        k2_vx[i] = ax[i];
        k2_vy[i] = ay[i];
    }

    // k3
    for (int i = 0; i < n; ++i) {
        tmp[i] = y[i];
        tmp[i].x += 0.5 * dt * k2_x[i];
        tmp[i].y += 0.5 * dt * k2_y[i];
        tmp[i].vx += 0.5 * dt * k2_vx[i];
        tmp[i].vy += 0.5 * dt * k2_vy[i];
    }
    compute_accel_all(tmp, n, G, ax, ay);
    for (int i = 0; i < n; ++i) {
        k3_x[i] = tmp[i].vx;
        k3_y[i] = tmp[i].vy;
        k3_vx[i] = ax[i];
        k3_vy[i] = ay[i];
    }

    // k4
    for (int i = 0; i < n; ++i) {
        tmp[i] = y[i];
        tmp[i].x += dt * k3_x[i];
        tmp[i].y += dt * k3_y[i];
        tmp[i].vx += dt * k3_vx[i];
        tmp[i].vy += dt * k3_vy[i];
    }
    compute_accel_all(tmp, n, G, ax, ay);
    for (int i = 0; i < n; ++i) {
        k4_x[i] = tmp[i].vx;
        k4_y[i] = tmp[i].vy;
        k4_vx[i] = ax[i];
        k4_vy[i] = ay[i];
    }

    // обновление
    for (int i = 0; i < n; ++i) {
        bodies[i].x = y[i].x + (dt / 6.0) * (k1_x[i] + 2 * k2_x[i] + 2 * k3_x[i] + k4_x[i]);
        bodies[i].y = y[i].y + (dt / 6.0) * (k1_y[i] + 2 * k2_y[i] + 2 * k3_y[i] + k4_y[i]);
        bodies[i].vx = y[i].vx + (dt / 6.0) * (k1_vx[i] + 2 * k2_vx[i] + 2 * k3_vx[i] + k4_vx[i]);
        bodies[i].vy = y[i].vy + (dt / 6.0) * (k1_vy[i] + 2 * k2_vy[i] + 2 * k3_vy[i] + k4_vy[i]);
    }
}

// 3. main с 3 телами
int main(void)
{
    const double G = 1.0;
    const double dt = 0.001;
    const int    steps = 50000;

    Body bodies[3];

    // "Солнце"
    bodies[0].x = 0.0;  bodies[0].y = 0.0;
    bodies[0].vx = 0.0; bodies[0].vy = 0.0;
    bodies[0].m = 1000.0;

    // Планета 1
    bodies[1].x = 5.0;   bodies[1].y = 0.0;
    bodies[1].vx = 0.0;  bodies[1].vy = 10.0;
    bodies[1].m = 1.0;

    // Планета 2
    bodies[2].x = -8.0;  bodies[2].y = 0.0;
    bodies[2].vx = 0.0;  bodies[2].vy = -8.0;
    bodies[2].m = 2.0;

    FILE* f;
    fopen_s(&f, "traj3_rk4.csv", "w");
    if (!f) { perror("traj3_rk4.csv"); return 1; }

    fprintf(f, "t");
    for (int i = 0; i < 3; ++i)
        fprintf(f, ",x%d,y%d", i, i);
    fprintf(f, "\n");

    double t = 0.0;
    for (int step = 0; step < steps; ++step) {
        fprintf(f, "%.6f", t);
        for (int i = 0; i < 3; ++i)
            fprintf(f, ",%.6f,%.6f", bodies[i].x, bodies[i].y);
        fprintf(f, "\n");

        step_rk4_n_bodies(bodies, 3, G, dt);
        t += dt;
    }

    fclose(f);
    return 0;
}
