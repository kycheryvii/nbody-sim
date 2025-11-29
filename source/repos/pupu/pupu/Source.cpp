#include <stdio.h>
#include <math.h>

typedef struct {
    double x, y;      // координаты
    double vx, vy;    // скорости
    double m;         // масса
} Body;

void step_euler_n_bodies(Body* bodies, int n, double G, double dt) {
    // массивы ускорений
    double ax[10] = { 0 };  // на первое время считаем, что n <= 10
    double ay[10] = { 0 };

    // 1. Считаем силы/ускорения от всех пар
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

    // 2. Обновляем скорости и координаты
    for (int i = 0; i < n; ++i) {
        bodies[i].vx += ax[i] * dt;
        bodies[i].vy += ay[i] * dt;
        bodies[i].x += bodies[i].vx * dt;
        bodies[i].y += bodies[i].vy * dt;
    }
}


int main(void) {
    const double G = 1.0;
    const double dt = 0.001;
    const int    steps = 50000;

    Body bodies[3];

    // "Солнце"
    bodies[0].x = 0.0;  bodies[0].y = 0.0;
    bodies[0].vx = 0.0; bodies[0].vy = 0.0;
    bodies[0].m = 1000.0;

    // Планета 1
    bodies[1].x = 5.0;  bodies[1].y = 0.0;
    bodies[1].vx = 0.0; bodies[1].vy = 10.0;
    bodies[1].m = 1.0;

    // Планета 2
    bodies[2].x = -8.0;  bodies[2].y = 0.0;
    bodies[2].vx = 0.0;  bodies[2].vy = -8.0;
    bodies[2].m = 2.0;

    FILE* f;
    fopen_s(&f, "traj3.csv", "w");
    if (!f) { perror("traj3.csv"); return 1; }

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

        step_euler_n_bodies(bodies, 3, G, dt);
        t += dt;
    }

    fclose(f);
    return 0;
}
