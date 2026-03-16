/*
 * ============================================================================
 *  Analisis de Estructural por Benjamin Garay (Porticos y Vigas)
 * ============================================================================
 */

#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <vector>
#include <cmath>
#include <string>
#include <algorithm>
#include <cassert>

/* ============================================================
   CONSTANTES GLOBALES
   ============================================================ */
static const double E_CONCRETO  = 217370.7;  /* kN/m2 */
static const double G_CONCRETO  =  90571.1;  /* kN/m2 */
static const double GAMMA_CONCR =     24.0;  /* kN/m3 */
static const double F_C         =    210.0;  /* kgf/cm2 */
static const double E_ACERO     = 200000.0;  /* kN/m2  */
static const double GAMMA_ACERO =     78.5;  /* kN/m3  */
static const double FY          =   4200.0;  /* kgf/cm2 */
static const double GRAVEDAD    =    9.806;  /* m/s2   */
static const int    MAX_GDL     =    300;

/* ============================================================
   ALGEBRA LINEAL BASICA
   ============================================================ */
typedef std::vector< std::vector<double> > Matrix;
typedef std::vector<double>                Vector;

Matrix make_matrix(int n, int m, double val)
{
    return Matrix(n, Vector(m, val));
}

Matrix make_matrix(int n, int m)
{
    return Matrix(n, Vector(m, 0.0));
}

void print_matrix(const Matrix& M, const std::string& title)
{
    if (!title.empty()) std::cout << "\n" << title << "\n";
    for (int i = 0; i < (int)M.size(); i++) {
        for (int j = 0; j < (int)M[i].size(); j++)
            std::cout << std::setw(12) << std::fixed << std::setprecision(4) << M[i][j];
        std::cout << "\n";
    }
}

void print_vector(const Vector& v, const std::string& title)
{
    if (!title.empty()) std::cout << "\n" << title << "\n";
    for (int i = 0; i < (int)v.size(); i++)
        std::cout << "  [" << (i+1) << "] = "
                  << std::fixed << std::setprecision(6) << v[i] << "\n";
}

/* Multiplicacion matriz x vector */
Vector mat_vec(const Matrix& A, const Vector& x)
{
    int n = (int)A.size();
    int m = (int)x.size();
    Vector y(n, 0.0);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
            y[i] += A[i][j] * x[j];
    return y;
}

/* Solucion sistema lineal Ax=b, eliminacion de Gauss con pivoteo */
bool gauss_solve(Matrix A, Vector b, Vector& x)
{
    int n = (int)A.size();
    x.assign(n, 0.0);
    for (int col = 0; col < n; col++) {
        int pivot = col;
        for (int row = col+1; row < n; row++)
            if (fabs(A[row][col]) > fabs(A[pivot][col]))
                pivot = row;
        std::swap(A[col], A[pivot]);
        std::swap(b[col], b[pivot]);
        if (fabs(A[col][col]) < 1e-15) return false;
        for (int row = col+1; row < n; row++) {
            double f = A[row][col] / A[col][col];
            b[row] -= f * b[col];
            for (int k = col; k < n; k++)
                A[row][k] -= f * A[col][k];
        }
    }
    for (int i = n-1; i >= 0; i--) {
        x[i] = b[i];
        for (int j = i+1; j < n; j++)
            x[i] -= A[i][j] * x[j];
        x[i] /= A[i][i];
    }
    return true;
}

/* ============================================================
   ESTRUCTURAS DE DATOS
   ============================================================ */
struct Nodo {
    int    id;
    double x, y;
    int    gdl[3]; /* 0=restringido, >0=numero de GDL libre */
    Nodo() : id(0), x(0), y(0) { gdl[0]=gdl[1]=gdl[2]=0; }
};

struct Seccion {
    double A;       /* area (m2)       */
    double I;       /* inercia (m4)    */
    double E;       /* elasticidad     */
    double G;       /* corte           */
    std::string nombre;
    Seccion() : A(0), I(0), E(E_CONCRETO), G(G_CONCRETO), nombre("Sin nombre") {}
};

struct Barra {
    int id;
    int nodo_i, nodo_j;
    int seccion_id;
    Barra() : id(0), nodo_i(0), nodo_j(0), seccion_id(0) {}
};

struct CargaNodal {
    int    nodo;
    double Px, Py, M;
};

struct CargaDistrib {
    int    barra;
    double wx, wy;
};

struct Estructura {
    std::string nombre;
    std::vector<Nodo>         nodos;
    std::vector<Seccion>      secciones;
    std::vector<Barra>        barras;
    std::vector<CargaNodal>   cargas_nodales;
    std::vector<CargaDistrib> cargas_distrib;
    int    n_gdl;
    Vector desplazamientos;
    Matrix K_global;
    Estructura() : n_gdl(0) {}
};

/* ============================================================
   FUNCION RAICES
   Usa biseccion para encontrar raices de f(x) en [li, lf]
   ============================================================ */
typedef double (*FuncPtr)(double);

std::vector<double> raices(FuncPtr f, double li, double lf,
                            int N_div, double tol)
{
    std::vector<double> roots;
    double h = (lf - li) / N_div;
    for (int i = 0; i < N_div; i++) {
        double a  = li + i * h;
        double b  = a + h;
        double fa = f(a), fb = f(b);
        if (fa * fb <= 0.0) {
            double lo = a, hi = b;
            for (int k = 0; k < 60; k++) {
                double mid = 0.5*(lo+hi);
                double fm  = f(mid);
                if (fabs(fm) < tol) { lo = hi = mid; break; }
                if (fa * fm < 0.0) { hi = mid; }
                else               { lo = mid; fa = fm; }
            }
            double root = 0.5*(lo+hi);
            bool dup = false;
            for (int j = 0; j < (int)roots.size(); j++)
                if (fabs(roots[j] - root) < 10*tol) { dup = true; break; }
            if (!dup) roots.push_back(root);
        }
    }
    return roots;
}

/* Funcion de ejemplo para demo de raices */
static double func_ejemplo(double x)
{
    return x*x*x - 3.0*x + 1.0;
}

/* ============================================================
   MATRICES DE RIGIDEZ
   ============================================================ */

/* Rigidez local elemento viga-columna (6x6) */
Matrix rigidez_local(double E, double A, double I, double L)
{
    double EAL  = E * A / L;
    double EIL  = E * I / L;
    double EIL2 = E * I / (L*L);
    double EIL3 = E * I / (L*L*L);

    Matrix k = make_matrix(6, 6);
    k[0][0] =  EAL;   k[0][3] = -EAL;
    k[3][0] = -EAL;   k[3][3] =  EAL;
    k[1][1] =  12.0*EIL3; k[1][2] =  6.0*EIL2; k[1][4] = -12.0*EIL3; k[1][5] =  6.0*EIL2;
    k[2][1] =   6.0*EIL2; k[2][2] =  4.0*EIL;  k[2][4] =  -6.0*EIL2; k[2][5] =  2.0*EIL;
    k[4][1] = -12.0*EIL3; k[4][2] = -6.0*EIL2; k[4][4] =  12.0*EIL3; k[4][5] = -6.0*EIL2;
    k[5][1] =   6.0*EIL2; k[5][2] =  2.0*EIL;  k[5][4] =  -6.0*EIL2; k[5][5] =  4.0*EIL;
    return k;
}

/* Matriz de transformacion (6x6) */
Matrix transformacion(double alfa)
{
    double c = cos(alfa), s = sin(alfa);
    Matrix T = make_matrix(6, 6);
    T[0][0] =  c;  T[0][1] = s;
    T[1][0] = -s;  T[1][1] = c;
    T[2][2] =  1.0;
    T[3][3] =  c;  T[3][4] = s;
    T[4][3] = -s;  T[4][4] = c;
    T[5][5] =  1.0;
    return T;
}

/* Traspuesta de una matriz */
Matrix transpuesta(const Matrix& A)
{
    int n = (int)A.size(), m = (int)A[0].size();
    Matrix At = make_matrix(m, n);
    for (int i = 0; i < n; i++)
        for (int j = 0; j < m; j++)
            At[j][i] = A[i][j];
    return At;
}

/* Multiplicacion de matrices */
Matrix mat_mul(const Matrix& A, const Matrix& B)
{
    int n = (int)A.size(), p = (int)A[0].size(), m = (int)B[0].size();
    Matrix C = make_matrix(n, m);
    for (int i = 0; i < n; i++)
        for (int k = 0; k < p; k++)
            for (int j = 0; j < m; j++)
                C[i][j] += A[i][k] * B[k][j];
    return C;
}

/* Rigidez global del elemento = Tt * k_local * T */
Matrix rigidez_global_elem(const Seccion& sec, double L, double alfa)
{
    Matrix kl = rigidez_local(sec.E, sec.A, sec.I, L);
    Matrix T  = transformacion(alfa);
    Matrix Tt = transpuesta(T);
    return mat_mul(Tt, mat_mul(kl, T));
}

/* ============================================================
   ASIGNACION DE GRADOS DE LIBERTAD
   ============================================================ */
void asignar_gdl(Estructura& est)
{
    int contador = 1;
    for (int i = 0; i < (int)est.nodos.size(); i++) {
        Nodo& nd = est.nodos[i];
        for (int k = 0; k < 3; k++) {
            if (nd.gdl[k] > 0)
                nd.gdl[k] = contador++;
        }
    }
    est.n_gdl = contador - 1;
}

/* ============================================================
   ENSAMBLAJE DE LA MATRIZ DE RIGIDEZ GLOBAL
   ============================================================ */
void ensamblar(Estructura& est)
{
    int n = est.n_gdl;
    est.K_global = make_matrix(n, n);

    for (int b = 0; b < (int)est.barras.size(); b++) {
        const Barra&   bar = est.barras[b];
        const Nodo&    ni  = est.nodos[bar.nodo_i];
        const Nodo&    nj  = est.nodos[bar.nodo_j];
        const Seccion& sec = est.secciones[bar.seccion_id];

        double dx = nj.x - ni.x;
        double dy = nj.y - ni.y;
        double L  = sqrt(dx*dx + dy*dy);
        if (L < 1e-12) {
            std::cerr << "ERROR: Barra " << bar.id << " tiene longitud cero.\n";
            continue;
        }
        double alfa = atan2(dy, dx);
        Matrix kg   = rigidez_global_elem(sec, L, alfa);

        int dof[6];
        dof[0] = ni.gdl[0]-1;
        dof[1] = ni.gdl[1]-1;
        dof[2] = ni.gdl[2]-1;
        dof[3] = nj.gdl[0]-1;
        dof[4] = nj.gdl[1]-1;
        dof[5] = nj.gdl[2]-1;

        for (int a = 0; a < 6; a++) {
            if (dof[a] < 0) continue;
            for (int c = 0; c < 6; c++) {
                if (dof[c] < 0) continue;
                est.K_global[dof[a]][dof[c]] += kg[a][c];
            }
        }
    }
}

/* ============================================================
   VECTOR DE FUERZAS NODALES
   ============================================================ */
Vector vector_fuerzas(const Estructura& est)
{
    Vector F(est.n_gdl, 0.0);

    /* Cargas nodales concentradas */
    for (int i = 0; i < (int)est.cargas_nodales.size(); i++) {
        const CargaNodal& cn = est.cargas_nodales[i];
        const Nodo&       nd = est.nodos[cn.nodo];
        if (nd.gdl[0] > 0) F[nd.gdl[0]-1] += cn.Px;
        if (nd.gdl[1] > 0) F[nd.gdl[1]-1] += cn.Py;
        if (nd.gdl[2] > 0) F[nd.gdl[2]-1] += cn.M;
    }

    /* Cargas distribuidas -> fuerzas equivalentes */
    for (int i = 0; i < (int)est.cargas_distrib.size(); i++) {
        const CargaDistrib& cd  = est.cargas_distrib[i];
        const Barra&        bar = est.barras[cd.barra];
        const Nodo&         ni  = est.nodos[bar.nodo_i];
        const Nodo&         nj  = est.nodos[bar.nodo_j];

        double dx   = nj.x - ni.x, dy = nj.y - ni.y;
        double L    = sqrt(dx*dx + dy*dy);
        double alfa = atan2(dy, dx);
        double c    = cos(alfa), s = sin(alfa);

        double qL   = cd.wy * L;
        double qL2  = cd.wy * L * L;
        double nxi  = cd.wx * L / 2.0;

        double Fxi  =  c * nxi - s * (qL/2.0);
        double Fyi  =  s * nxi + c * (qL/2.0);
        double Mi   = -qL2 / 12.0;
        double Fxj  =  c * nxi - s * (qL/2.0);
        double Fyj  =  s * nxi + c * (qL/2.0);
        double Mj   =  qL2 / 12.0;

        int dof[6];
        dof[0] = ni.gdl[0]-1; dof[1] = ni.gdl[1]-1; dof[2] = ni.gdl[2]-1;
        dof[3] = nj.gdl[0]-1; dof[4] = nj.gdl[1]-1; dof[5] = nj.gdl[2]-1;
        double f[6] = {Fxi, Fyi, Mi, Fxj, Fyj, Mj};
        for (int k = 0; k < 6; k++)
            if (dof[k] >= 0) F[dof[k]] += f[k];
    }
    return F;
}

/* ============================================================
   ANALISIS ESTRUCTURAL PRINCIPAL
   ============================================================ */
bool analizar(Estructura& est)
{
    if (est.nodos.empty() || est.barras.empty()) {
        std::cout << "ERROR: La estructura no tiene nodos o barras definidos.\n";
        return false;
    }
    asignar_gdl(est);
    ensamblar(est);
    Vector F = vector_fuerzas(est);

    if (est.n_gdl == 0) {
        std::cout << "ERROR: Todos los GDL estan restringidos.\n";
        return false;
    }
    bool ok = gauss_solve(est.K_global, F, est.desplazamientos);
    if (!ok) {
        std::cout << "ERROR: Matriz singular (estructura inestable).\n";
        return false;
    }
    return true;
}

/* ============================================================
   FUERZAS INTERNAS
   ============================================================ */
struct FuerzasInternas {
    int    barra_id;
    double N, Vy, Mi, Mj;
};

std::vector<FuerzasInternas> calcular_fuerzas(const Estructura& est)
{
    std::vector<FuerzasInternas> res;
    for (int b = 0; b < (int)est.barras.size(); b++) {
        const Barra&   bar = est.barras[b];
        const Nodo&    ni  = est.nodos[bar.nodo_i];
        const Nodo&    nj  = est.nodos[bar.nodo_j];
        const Seccion& sec = est.secciones[bar.seccion_id];

        double dx   = nj.x - ni.x, dy = nj.y - ni.y;
        double L    = sqrt(dx*dx + dy*dy);
        double alfa = atan2(dy, dx);

        int dof[6];
        dof[0] = ni.gdl[0]-1; dof[1] = ni.gdl[1]-1; dof[2] = ni.gdl[2]-1;
        dof[3] = nj.gdl[0]-1; dof[4] = nj.gdl[1]-1; dof[5] = nj.gdl[2]-1;

        Vector u_global(6, 0.0);
        for (int k = 0; k < 6; k++)
            if (dof[k] >= 0) u_global[k] = est.desplazamientos[dof[k]];

        Matrix T       = transformacion(alfa);
        Vector u_local = mat_vec(T, u_global);
        Matrix kl      = rigidez_local(sec.E, sec.A, sec.I, L);
        Vector f_local = mat_vec(kl, u_local);

        FuerzasInternas fi;
        fi.barra_id = bar.id;
        fi.N  = -f_local[0];
        fi.Vy =  f_local[1];
        fi.Mi =  f_local[2];
        fi.Mj = -f_local[5];
        res.push_back(fi);
    }
    return res;
}

/* ============================================================
   ANALISIS SISMICO SIMPLIFICADO (Norma E.030 - 2018)
   ============================================================ */
struct ParametrosSismicos {
    int    zona, perfil, categoria;
    double Z, U, S, Tp, Tl, C, Rd, V, peso_total;
};

static const double Z_TABLE[4]    = {0.10, 0.25, 0.35, 0.45};
static const double U_TABLE[4]    = {1.50, 1.40, 1.30, 1.00};
static const double S_TABLE[4][4] = {
    {0.8, 0.8, 0.8, 0.8},
    {1.0, 1.0, 1.0, 1.0},
    {1.2, 1.2, 1.2, 1.2},
    {1.6, 1.4, 1.2, 1.1}
};
static const double TP_TABLE[4]   = {0.3, 0.4, 0.6, 1.0};
static const double TL_TABLE[4]   = {3.0, 2.5, 2.0, 1.6};
static const double RD_TABLE[3]   = {8.0, 7.0, 6.0};

ParametrosSismicos calcular_sismo(int zona, int perfil, int categoria,
                                   double T, double peso, int sistema)
{
    ParametrosSismicos ps;
    ps.zona       = zona;
    ps.perfil     = perfil;
    ps.categoria  = categoria;
    ps.peso_total = peso;

    int iz = zona      - 1; if (iz < 0) iz = 0; if (iz > 3) iz = 3;
    int ip = perfil    - 1; if (ip < 0) ip = 0; if (ip > 3) ip = 3;
    int ic = categoria - 1; if (ic < 0) ic = 0; if (ic > 3) ic = 3;
    int is = sistema   - 1; if (is < 0) is = 0; if (is > 2) is = 2;

    ps.Z  = Z_TABLE[iz];
    ps.U  = U_TABLE[ic];
    ps.S  = S_TABLE[ip][iz];
    ps.Tp = TP_TABLE[ip];
    ps.Tl = TL_TABLE[ip];
    ps.Rd = RD_TABLE[is];

    if      (T < ps.Tp)  ps.C = 2.5;
    else if (T < ps.Tl)  ps.C = 2.5 * (ps.Tp / T);
    else                  ps.C = 2.5 * (ps.Tp * ps.Tl / (T*T));
    if (ps.C < 0.11) ps.C = 0.11;

    ps.V = (ps.Z * ps.U * ps.C * ps.S / ps.Rd) * peso;
    return ps;
}

void mostrar_sismo(const ParametrosSismicos& ps)
{
    std::cout << "\n==============================================\n";
    std::cout << "  ANALISIS SISMICO (E.030 - 2018)\n";
    std::cout << "==============================================\n";
    std::cout << "  Zona         : " << ps.zona      << "  (Z=" << ps.Z  << ")\n";
    std::cout << "  Perfil suelo : S" << ps.perfil   << "  (S=" << ps.S  << ")\n";
    std::cout << "  Categoria    : "  << ps.categoria << "  (U=" << ps.U  << ")\n";
    std::cout << "  C calculado  : " << std::fixed << std::setprecision(3) << ps.C  << "\n";
    std::cout << "  Rd           : " << ps.Rd << "\n";
    std::cout << "  Peso total   : " << ps.peso_total << " kN\n";
    std::cout << "  V basal      : " << std::setprecision(2) << ps.V << " kN\n";
    std::cout << "==============================================\n";
}

/* ============================================================
   MOSTRAR RESULTADOS
   ============================================================ */
void mostrar_resultados(const Estructura& est,
                        const std::vector<FuerzasInternas>& fi)
{
    std::cout << "\n==============================================\n";
    std::cout << "  DESPLAZAMIENTOS NODALES\n";
    std::cout << "==============================================\n";
    std::cout << std::left
              << std::setw(6)  << "GDL"
              << std::setw(16) << "u (m)" << "\n";
    for (int i = 0; i < (int)est.desplazamientos.size(); i++)
        std::cout << std::setw(6) << (i+1)
                  << std::setw(16) << std::fixed << std::setprecision(8)
                  << est.desplazamientos[i] << "\n";

    std::cout << "\n==============================================\n";
    std::cout << "  FUERZAS INTERNAS EN BARRAS\n";
    std::cout << "==============================================\n";
    std::cout << std::left
              << std::setw(6)  << "Barra"
              << std::setw(14) << "N (kN)"
              << std::setw(14) << "Vy (kN)"
              << std::setw(14) << "Mi (kN.m)"
              << std::setw(14) << "Mj (kN.m)" << "\n";
    for (int i = 0; i < (int)fi.size(); i++)
        std::cout << std::setw(6)  << fi[i].barra_id
                  << std::setw(14) << std::fixed << std::setprecision(4) << fi[i].N
                  << std::setw(14) << fi[i].Vy
                  << std::setw(14) << fi[i].Mi
                  << std::setw(14) << fi[i].Mj << "\n";
}

/* ============================================================
   EJEMPLO INCORPORADO: Portico 2 pisos
   - 2 pisos, altura 3.0 m, longitud viga 5.0 m
   - Columna: 0.30x0.30 m  |  Viga: 0.25x0.50 m
   - Carga distribuida viga: 20 kN/m
   - Carga sismica nodal: 40 kN piso1, 60 kN piso2
   ============================================================ */
Estructura crear_ejemplo()
{
    Estructura est;
    est.nombre = "Portico 2 pisos (ejemplo por defecto)";

    /* Secciones */
    Seccion col;
    col.nombre = "Columna 30x30";
    col.A = 0.30 * 0.30;
    col.I = (0.30 * 0.30*0.30*0.30) / 12.0;
    col.E = E_CONCRETO;
    col.G = G_CONCRETO;
    est.secciones.push_back(col);

    Seccion viga;
    viga.nombre = "Viga 25x50";
    viga.A = 0.25 * 0.50;
    viga.I = (0.25 * 0.50*0.50*0.50) / 12.0;
    viga.E = E_CONCRETO;
    viga.G = G_CONCRETO;
    est.secciones.push_back(viga);

    /* Nodos: gdl[k]=1 libre, gdl[k]=0 restringido */
    /* Base izquierda: nodo 0 */
    { Nodo nd; nd.id=1; nd.x=0.0; nd.y=0.0;
      nd.gdl[0]=0; nd.gdl[1]=0; nd.gdl[2]=0; est.nodos.push_back(nd); }
    /* Base derecha: nodo 1 */
    { Nodo nd; nd.id=2; nd.x=5.0; nd.y=0.0;
      nd.gdl[0]=0; nd.gdl[1]=0; nd.gdl[2]=0; est.nodos.push_back(nd); }
    /* Piso 1 izquierda: nodo 2 */
    { Nodo nd; nd.id=3; nd.x=0.0; nd.y=3.0;
      nd.gdl[0]=1; nd.gdl[1]=1; nd.gdl[2]=1; est.nodos.push_back(nd); }
    /* Piso 1 derecha: nodo 3 */
    { Nodo nd; nd.id=4; nd.x=5.0; nd.y=3.0;
      nd.gdl[0]=1; nd.gdl[1]=1; nd.gdl[2]=1; est.nodos.push_back(nd); }
    /* Piso 2 izquierda: nodo 4 */
    { Nodo nd; nd.id=5; nd.x=0.0; nd.y=6.0;
      nd.gdl[0]=1; nd.gdl[1]=1; nd.gdl[2]=1; est.nodos.push_back(nd); }
    /* Piso 2 derecha: nodo 5 */
    { Nodo nd; nd.id=6; nd.x=5.0; nd.y=6.0;
      nd.gdl[0]=1; nd.gdl[1]=1; nd.gdl[2]=1; est.nodos.push_back(nd); }

    /* Barras (nodo_i, nodo_j, seccion_id)  indices 0-based */
    { Barra b; b.id=1; b.nodo_i=0; b.nodo_j=2; b.seccion_id=0; est.barras.push_back(b); }
    { Barra b; b.id=2; b.nodo_i=1; b.nodo_j=3; b.seccion_id=0; est.barras.push_back(b); }
    { Barra b; b.id=3; b.nodo_i=2; b.nodo_j=4; b.seccion_id=0; est.barras.push_back(b); }
    { Barra b; b.id=4; b.nodo_i=3; b.nodo_j=5; b.seccion_id=0; est.barras.push_back(b); }
    { Barra b; b.id=5; b.nodo_i=2; b.nodo_j=3; b.seccion_id=1; est.barras.push_back(b); }
    { Barra b; b.id=6; b.nodo_i=4; b.nodo_j=5; b.seccion_id=1; est.barras.push_back(b); }

    /* Cargas distribuidas en vigas (20 kN/m hacia abajo) */
    { CargaDistrib cd; cd.barra=4; cd.wx=0.0; cd.wy=-20.0; est.cargas_distrib.push_back(cd); }
    { CargaDistrib cd; cd.barra=5; cd.wx=0.0; cd.wy=-20.0; est.cargas_distrib.push_back(cd); }

    /* Cargas sismicas horizontales */
    { CargaNodal cn; cn.nodo=2; cn.Px=40.0; cn.Py=0.0; cn.M=0.0; est.cargas_nodales.push_back(cn); }
    { CargaNodal cn; cn.nodo=4; cn.Px=60.0; cn.Py=0.0; cn.M=0.0; est.cargas_nodales.push_back(cn); }

    return est;
}

/* ============================================================
   ENTRADA INTERACTIVA DE DATOS
   ============================================================ */
void entrada_nodos(Estructura& est)
{
    int n;
    std::cout << "Numero de nodos: "; std::cin >> n;
    est.nodos.clear();
    for (int i = 0; i < n; i++) {
        Nodo nd; nd.id = i+1;
        std::cout << "  Nodo " << nd.id << " - x (m): "; std::cin >> nd.x;
        std::cout << "  Nodo " << nd.id << " - y (m): "; std::cin >> nd.y;
        std::cout << "  GDL ux libre? (1=si, 0=no): "; std::cin >> nd.gdl[0];
        std::cout << "  GDL uy libre? (1=si, 0=no): "; std::cin >> nd.gdl[1];
        std::cout << "  GDL theta libre? (1=si, 0=no): "; std::cin >> nd.gdl[2];
        est.nodos.push_back(nd);
    }
}

void entrada_secciones(Estructura& est)
{
    int n;
    std::cout << "Numero de secciones: "; std::cin >> n;
    est.secciones.clear();
    for (int i = 0; i < n; i++) {
        Seccion sec;
        std::cout << "  Seccion " << (i+1) << " - A (m2): ";  std::cin >> sec.A;
        std::cout << "  Seccion " << (i+1) << " - I (m4): ";  std::cin >> sec.I;
        std::cout << "  Seccion " << (i+1) << " - E (kN/m2) [ENTER=concreto]: ";
        std::string line; std::cin.ignore();
        std::getline(std::cin, line);
        sec.E = line.empty() ? E_CONCRETO : atof(line.c_str());
        est.secciones.push_back(sec);
    }
}

void entrada_barras(Estructura& est)
{
    int n;
    std::cout << "Numero de barras: "; std::cin >> n;
    est.barras.clear();
    for (int i = 0; i < n; i++) {
        Barra b; b.id = i+1;
        std::cout << "  Barra " << b.id << " - nodo i (1-based): ";
        std::cin >> b.nodo_i; b.nodo_i--;
        std::cout << "  Barra " << b.id << " - nodo j (1-based): ";
        std::cin >> b.nodo_j; b.nodo_j--;
        std::cout << "  Barra " << b.id << " - seccion id (1-based): ";
        std::cin >> b.seccion_id; b.seccion_id--;
        est.barras.push_back(b);
    }
}

void entrada_cargas(Estructura& est)
{
    int nc;
    std::cout << "Num. cargas nodales: "; std::cin >> nc;
    est.cargas_nodales.clear();
    for (int i = 0; i < nc; i++) {
        CargaNodal cn;
        std::cout << "  Carga " << (i+1) << " - nodo (1-based): ";
        std::cin >> cn.nodo; cn.nodo--;
        std::cout << "  Carga " << (i+1) << " - Px (kN): ";  std::cin >> cn.Px;
        std::cout << "  Carga " << (i+1) << " - Py (kN): ";  std::cin >> cn.Py;
        std::cout << "  Carga " << (i+1) << " - M (kN.m): "; std::cin >> cn.M;
        est.cargas_nodales.push_back(cn);
    }
    int nd;
    std::cout << "Num. cargas distribuidas: "; std::cin >> nd;
    est.cargas_distrib.clear();
    for (int i = 0; i < nd; i++) {
        CargaDistrib cd;
        std::cout << "  Dist " << (i+1) << " - barra (1-based): ";
        std::cin >> cd.barra; cd.barra--;
        std::cout << "  Dist " << (i+1) << " - wx (kN/m): "; std::cin >> cd.wx;
        std::cout << "  Dist " << (i+1) << " - wy (kN/m): "; std::cin >> cd.wy;
        est.cargas_distrib.push_back(cd);
    }
}

/* ============================================================
   EXPORTAR CSV
   ============================================================ */
void exportar_csv(const Estructura& est,
                  const std::vector<FuerzasInternas>& fi)
{
    std::string nombre_archivo = "RESULTADOS_AE.csv";
    std::ofstream out(nombre_archivo.c_str());
    if (!out) {
        std::cerr << "No se pudo abrir " << nombre_archivo << "\n";
        return;
    }
    out << "RESULTADOS_AE\n\n";
    out << "DESPLAZAMIENTOS\nGDL,u(m)\n";
    for (int i = 0; i < (int)est.desplazamientos.size(); i++)
        out << (i+1) << "," << std::fixed << std::setprecision(9)
            << est.desplazamientos[i] << "\n";
    out << "\nFUERZAS INTERNAS\nBarra,N(kN),Vy(kN),Mi(kN.m),Mj(kN.m)\n";
    for (int i = 0; i < (int)fi.size(); i++)
        out << fi[i].barra_id << ","
            << std::fixed << std::setprecision(4)
            << fi[i].N << "," << fi[i].Vy << ","
            << fi[i].Mi << "," << fi[i].Mj << "\n";
    std::cout << "Resultados exportados a: " << nombre_archivo << "\n";
}

/* ============================================================
   MENU PRINCIPAL
   ============================================================ */
void menu_principal()
{
    std::cout << "\n";
    std::cout << "+===============================================================+\n";
    std::cout << "|          ANALISIS ESTRUCTURAL | POR BENJAMIN                  |\n";
    std::cout << "+===============================================================+\n";
    std::cout << "\n";

    Estructura est;
    est = crear_ejemplo();

    bool continuar = true;
    while (continuar) {
        std::cout << "\n+-----------------------------------------+\n";
        std::cout << "|  MENU PRINCIPAL                         |\n";
        std::cout << "|  1. Analizar estructura actual          |\n";
        std::cout << "|  2. Ingresar nueva estructura           |\n";
        std::cout << "|  3. Analisis sismico (E.030-2018)       |\n";
        std::cout << "|  4. Mostrar datos actuales              |\n";
        std::cout << "|  5. Exportar resultados a CSV           |\n";
        std::cout << "|  6. Demo: raices de funcion             |\n";
        std::cout << "|  0. Salir                               |\n";
        std::cout << "+-----------------------------------------+\n";
        std::cout << "Opcion: ";

        int op = -1;
        std::cin >> op;
        if (std::cin.fail()) {
            std::cin.clear();
            std::cin.ignore(1000, '\n');
            continue;
        }

        switch (op) {
            case 1: {
                std::cout << "\nAnalizando: " << est.nombre << " ...\n";
                if (analizar(est)) {
                    std::vector<FuerzasInternas> fi = calcular_fuerzas(est);
                    mostrar_resultados(est, fi);
                }
                break;
            }
            case 2: {
                est = Estructura();
                std::cout << "Nombre de la estructura: ";
                std::cin.ignore();
                std::getline(std::cin, est.nombre);
                entrada_nodos(est);
                entrada_secciones(est);
                entrada_barras(est);
                entrada_cargas(est);
                break;
            }
            case 3: {
                int zona, perfil, cat, sis;
                double T, P;
                std::cout << "Zona (1-4): ";                          std::cin >> zona;
                std::cout << "Perfil suelo (1=S1,2=S2,3=S3,4=S4): "; std::cin >> perfil;
                std::cout << "Categoria (1=A, 2=B, 3=C): ";           std::cin >> cat;
                std::cout << "Sistema (1=porticos,2=dual,3=muros): "; std::cin >> sis;
                std::cout << "Periodo fundamental T (s): ";           std::cin >> T;
                std::cout << "Peso total estructura (kN): ";          std::cin >> P;
                ParametrosSismicos ps = calcular_sismo(zona,perfil,cat,T,P,sis);
                mostrar_sismo(ps);
                break;
            }
            case 4: {
                std::cout << "\nEstructura  : " << est.nombre << "\n";
                std::cout << "  Nodos     : " << est.nodos.size()     << "\n";
                std::cout << "  Secciones : " << est.secciones.size() << "\n";
                std::cout << "  Barras    : " << est.barras.size()    << "\n";
                std::cout << "  C. Nodal  : " << est.cargas_nodales.size() << "\n";
                std::cout << "  C. Distrib: " << est.cargas_distrib.size() << "\n";
                break;
            }
            case 5: {
                if (est.desplazamientos.empty()) {
                    std::cout << "Primero ejecute el analisis (opcion 1).\n";
                } else {
                    std::vector<FuerzasInternas> fi = calcular_fuerzas(est);
                    exportar_csv(est, fi);
                }
                break;
            }
            case 6: {
                std::cout << "\nEjemplo: raices de f(x)=x^3-3x+1  en [-3, 3]\n";
                std::vector<double> roots = raices(func_ejemplo, -3.0, 3.0, 1000, 1e-9);
                std::cout << "Raices encontradas: " << roots.size() << "\n";
                for (int i = 0; i < (int)roots.size(); i++)
                    std::cout << "  x = " << std::fixed << std::setprecision(8)
                              << roots[i]
                              << "   f(x) = " << func_ejemplo(roots[i]) << "\n";
                break;
            }
            case 0:
                continuar = false;
                break;
            default:
                std::cout << "Opcion no valida.\n";
        }
    }
    std::cout << "Gracias por usar programa de Analisis Estructural por Benjamin.\n";
}

/* ============================================================
   MAIN
   ============================================================ */
int main()
{
    menu_principal();
    return 0;
}
