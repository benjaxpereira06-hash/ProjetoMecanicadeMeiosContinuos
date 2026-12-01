/*
 * Seccao circular de uma esfera em agua com corante. Simulacao 2D em C11.
 *
 * Versao da experiencia fotografada com a caneca (cilindro de 8 cm visto de
 * cima), derivada de esfera_50x25_v2.c com as mesmas alteracoes que
 * placa_50x25_v3.c: folga de 1.5 cm entre o disco e a parede em cada extremo
 * do percurso, movimento desde o instante inicial, faixas de corante medidas
 * na fotografia. Movimento de 0 a 6.3 s; a simulacao termina aos 8 s.
 *
 * Massa volumica na agua: rho(c) = 1000 + 230*c em kg/m3. Em cada uma das
 * duas projecoes, a mesma face livre tem um unico peso rho_agua/rho_face,
 * usado no sistema do potencial e na correcao da velocidade. A viscosidade
 * cinematica e a difusividade permanecem constantes. No MAT obtem-se rho
 * no fluido por 1000+230*Fnnn(:,:,3); as celulas solidas sao mascaradas.
 * balanco_corante (9 x passos): t, integral inicial de c, acrescimo da fonte,
 * variacoes na redistribuicao a meio e no fim do passo, na difusao, na
 * adveccao e na correcao global, e integral final. Integrais em m2 por
 * unidade de profundidade.
 *
 * CORRECAO GLOBAL DO CORANTE (versao _rho_global): no fim de cada passo,
 * depois da adveccao do corante e antes de o passo seguinte calcular o
 * campo de velocidade (as duas projecoes usam rho(c)), todas as
 * concentracoes sao multiplicadas pelo mesmo fator
 * integral_de_referencia / integral_atual. A referencia e o integral inicial (nao ha fontes de corante).
 * A correcao repoe o total de corante mas nao muda a forma da distribuicao:
 * o corante criado pela adveccao junto de um objeto em movimento continua a
 * aparecer, com todas as concentracoes reduzidas na mesma proporcao.
 * O resto do algoritmo e igual ao da versao _rho.
 *
 * Visual Studio, "x64 Native Tools Command Prompt":
 *     cl /nologo /O2 /std:c11 /TC esfera_50x25_v3_rho_global.c /Fe:esfera_50x25_v3_rho_global.exe
 *     esfera_50x25_v3_rho_global.exe
 * GCC (por exemplo, MinGW):
 *     gcc -O2 -std=c11 esfera_50x25_v3_rho_global.c -o esfera_50x25_v3_rho_global.exe -lm
 *
 * O resultado fica em esfera_50x25_v3_rho_global.mat, na pasta de execucao. No Scilab:
 *     loadmatfile("esfera_50x25_v3_rho_global.mat","animar"); execstr(animar);
 * Para abrir apenas a imagem aos 3 segundos:
 *     loadmatfile("esfera_50x25_v3_rho_global.mat","F090","info");
 *     u=F090(:,:,1); v=F090(:,:,2); d=F090(:,:,3);
 * Fnnn(i,j,c): i cresce para a direita (1..1024), j para cima (1..512);
 * u,v em m/s, d e a concentracao (faixas iniciais com d=1). Os campos usam
 * float64. O MAT completo ocupa cerca de 6.4 GB (240 imagens, 400 passos).
 * Coluna k de info: t (s), primeira/ultima coluna e primeira/ultima linha da
 * caixa que delimita o disco (indices Scilab inclusivos), velocidade (m/s),
 * comprimento horizontal da caixa (m). O lado da celula e info(7,k)/size(F,1).
 * Uxnnn e Vynnn guardam as faces corrigidas no fim do passo nnn, t=nnn/50 s.
 * Em Scilab, as faces esquerda/direita de (i,j) sao Uxnnn(i,j) e Uxnnn(i+1,j);
 * as faces inferior/superior sao Vynnn(i,j) e Vynnn(i,j+1), em m/s.
 * Cada coluna de balanco contem t (s), caudal de agua no corte vertical
 * junto ao centro e referencia -U*D_corte (cm2/s, direita positiva),
 * divergencia RMS e maxima absoluta na agua e maxima absoluta nas celulas
 * de agua que partilham uma face com o disco (s^-1).
 *
 * Caixa de 50 x 25 cm, 1024 x 512 celulas quadradas de 0.48828 mm.
 * Dez faixas de corante com as posicoes, larguras e comprimentos medidos na
 * fotografia (mancha ignorada). A fotografia foi rodada 180 graus para que o
 * movimento aponte para +x; a escala e 13.66 px/cm nas duas direcoes.
 * As faixas tem d=1 e ocupam apenas agua; o resto da agua e o disco comecam
 * sem corante. A agua parte do repouso.
 * O disco tem 164 celulas de diametro (8.008 cm), linhas 175 a 338, centrado
 * na altura da caixa. Uma celula pertence ao disco se o seu centro estiver a
 * uma distancia <= 82 celulas do centro. As 240 imagens correspondem a
 * t=k/30 s (k=1,...,240), com interpolacao entre os 400 passos de 0.02 s.
 * MacCormack semi-Lagrangiano corrige a adveccao de d e a auto-adveccao
 * de u e v. A difusao do corante e a viscosidade usam Euler implicito.
 *
 * A viscosidade e a adveccao usam velocidades nos centros das celulas.
 * Cada projecao corrige uma velocidade normal por face partilhada e
 * reconstroi as componentes nos centros. A primeira usa a esfera a meio do
 * passo, a segunda usa a posicao e a velocidade finais. Gauss-Seidel na
 * projecao: 50000 varrimentos em cada projecao dos primeiros e dos ultimos
 * 25 passos do movimento (0--0.5 e 5.8--6.3 s). A segunda projecao do passo
 * que termina em 6.3 s ja impoe a paragem. Nos outros passos, 20000
 * varrimentos. Em todos os passos, cada uma das duas projecoes parte do
 * potencial que ela propria obteve no passo anterior (warm start; no
 * primeiro passo, de potencial nulo). 25 varrimentos por difusao.
 * O disco move-se por translacao horizontal prescrita, sem rotacao.
 * As quatro paredes exteriores estao fechadas. Com h=0.48828125 mm, a folga
 * arredonda para 31 celulas (1.5137 cm). O centro percorre 798 celulas
 * (38.965 cm) em 6.3 s, a 0.06185 m/s; no instante inicial o disco ja tem
 * essa velocidade. A mascara usa a posicao mais proxima na grelha.
 * De 6.3 a 8 s o disco esta parado e a agua continua a evoluir.
 *
 * Agua a cerca de 20 graus C: nu = mu/rho, com mu ~ 1.002 mPa.s e
 * rho ~ 998.2 kg/m3. Aproximacao para agua da torneira. O corante de
 * referencia e azul brilhante FCF (E133) diluido, D = 5.68e-10 m2/s.
 * Referencias:
 *   https://graphics.cs.cmu.edu/nsp/course/15-464/Fall05/papers/StamFluidforGames.pdf
 *   https://www.cs.ubc.ca/~rbridson/fluidsimulation/fluids_notes.pdf (cap. 4)
 *   https://doi.org/10.1007/s10915-007-9166-4
 *   https://doi.org/10.1063/1.3043575
 *   https://doi.org/10.1063/1.4989627
 */
#ifdef _MSC_VER
#define _CRT_SECURE_NO_WARNINGS
#endif
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#else
#include <unistd.h>
#endif

/* NX colunas (x) e NY linhas (y). Celulas quadradas: h = box_x/NX = box_y/NY. */
enum { NX=1024, NY=512, STRIDE=NX+2, COUNT=STRIDE*(NY+2),
       XFACE_COUNT=(NX+1)*NY, YFACE_COUNT=NX*(NY+1), DIAMETER=164,
       WALL_GAP=31, TRAVEL_CELLS=NX-DIAMETER-2*WALL_GAP,
       DYE_STRIPES=10, DYE_SECTIONS=26,
       HZ=50, FPS=30, SECONDS=8, FRAMES=FPS*SECONDS,
       MOVE_STEPS=315, TRANSIENT_SWEEPS=50000, WARM_SWEEPS=20000,
       TRANSIENT_STEPS=HZ/2, DIFFUSION_SWEEPS=25 };
enum { WEST=1, EAST=2, SOUTH=4, NORTH=8, SOLID=16 };
typedef enum { DYE, VX, VY } Component;
typedef struct { int x0, x1, y0, y1; } Disk;
typedef struct { double u[COUNT], v[COUNT], d[COUNT]; } State;
_Static_assert(DIAMETER>0 && DIAMETER<NX && DIAMETER<NY,"o disco tem de caber na caixa");
_Static_assert(WALL_GAP>0 && TRAVEL_CELLS>0,"as duas folgas e o disco tem de caber na caixa");
_Static_assert(MOVE_STEPS>2*TRANSIENT_STEPS && MOVE_STEPS<=HZ*SECONDS,"o movimento tem de caber na simulacao");

static const double box_x=0.50, box_y=0.25, h_cell=0.50/NX;
static const double nu=1.004e-6, diffusivity=5.68e-10, initial_dye=1.0;
/* Duracao do movimento: MOVE_STEPS passos de 1/HZ s (6.3 s). */
static const double move_time=(double)MOVE_STEPS/HZ;
static const int dir[4]={-1, 1, -STRIDE, STRIDE};
static const unsigned char bit[4]={WEST, EAST, SOUTH, NORTH};
static State states[2];
static double visc_u[COUNT], visc_v[COUNT], dye_tmp[COUNT];
/* Um potencial por projecao. Guardam a solucao de um passo para o seguinte. */
static double potential_first[COUNT], potential_second[COUNT], rhs[COUNT], predictor[COUNT];
static double face_u[XFACE_COUNT], face_v[YFACE_COUNT];
/* A massa volumica esta em kg/m3; c e a concentracao normalizada na agua. */
static const double rho_water=1000.0, rho_contrast=230.0;
static double mixture_density(double c) { return rho_water+rho_contrast*c; }

/* Um coeficiente por face livre. O indice k designa as faces leste e norte
 * da celula k; oeste e sul usam a entrada da celula vizinha. */
static double weight_east[COUNT], weight_north[COUNT], inverse_diagonal[COUNT];
static int forward_base[COUNT];  /* primeiro dos quatro doadores de agua, ou zero */
static unsigned char boundary[COUNT], disk_faces[COUNT];
static int row_inset[DIAMETER];
static int layer[COUNT];
static double frame_d0[COUNT], frame_d1[COUNT];
static double frame_data[3*NX*NY];
static fpos_t frame_positions[FRAMES];
enum { BALANCE_ROWS=6 };
static double balance[HZ*SECONDS][BALANCE_ROWS];
enum { DC_TIME, DC_BEGIN, DC_SOURCE, DC_REMAP_MID, DC_REMAP_END,
       DC_DIFFUSION, DC_ADVECTION, DC_GLOBAL, DC_END, DC_ROWS };
/* Correcao global: integral de referencia (m2) e ultimo fator aplicado. */
static double dye_reference=0.0, global_factor=1.0;
static double dye_balance[HZ*SECONDS][DC_ROWS];
static FILE *output;
static char part_name[64];
static const char final_name[]="esfera_50x25_v3_rho_global.mat";
static double max_remap_error=0.0;

static void fail(const char *message)
{
    fprintf(stderr,"Erro: %s\n",message);
    if (output) { fclose(output); remove(part_name); }
    exit(EXIT_FAILURE);
}

static int cell(int i, int j) { return i+STRIDE*j; }
/* Face direita de (i,j), i=0..NX; face superior de (i,j), j=0..NY. */
static int xface(int i, int j) { return i+(NX+1)*(j-1); }
static int yface(int i, int j) { return (i-1)+NX*j; }
static int in_box(int i, int j) { return i>=1 && i<=NX && j>=1 && j<=NY; }

/* Cada linha do disco e um unico intervalo de celulas. A mesma tabela
 * define a mascara e as faces que podem interromper uma trajetoria.
 * Coordenadas duplicadas permitem testar o raio de meia celula sem arredondar. */
static void init_disk_shape(void)
{
    for (int row=0; row<DIAMETER; ++row) {
        const int dy=2*row-(DIAMETER-1);
        for (int col=0; col<DIAMETER; ++col) {
            const int dx=2*col-(DIAMETER-1);
            if (dx*dx+dy*dy<=DIAMETER*DIAMETER) {
                row_inset[row]=col;
                break;
            }
        }
    }
}
static int inside(Disk p, int i, int j)
{
    if (j<p.y0 || j>p.y1 || i<p.x0 || i>p.x1) return 0;
    const int inset=row_inset[j-p.y0];
    return i>=p.x0+inset && i<=p.x1-inset;
}
static double disk_speed(void) { return TRAVEL_CELLS*h_cell/move_time; }
static double speed_at(double t) { return t>=0.0 && t<move_time ? disk_speed() : 0.0; }
static Disk disk_at(double t)
{
    const double f=fmax(0.0,fmin(1.0,t/move_time));
    Disk p;
    p.x0=1+WALL_GAP+(int)floor(TRAVEL_CELLS*f+0.5);
    p.x1=p.x0+DIAMETER-1;
    p.y0=1+(NY-DIAMETER)/2;
    p.y1=p.y0+DIAMETER-1;
    return p;
}

/* A fotografia foi rodada 180 graus para que o movimento aponte para +x
 * (x_sim = 50 cm - x_foto, y_sim = distancia ao bordo superior da foto).
 * Interior do reservatorio na foto: x de 48.5 a 731.5 px, y de 18.5 a 360 px
 * (13.66 px/cm nas duas direcoes). Para cada faixa: inicio e fim em x (cm) e,
 * em seccoes a cada 2 cm (x = 0, 2, ..., 50 cm), o centro y e a largura total
 * (cm), medidos a meia altura do contraste local do corante. Entre seccoes
 * interpola-se linearmente. A mancha da fotografia foi ignorada (as faixas 1
 * e 2 sao interpoladas por baixo dela); a faixa 10 continua por baixo do
 * reflexo da cabeca ate ao mesmo inicio que as outras. */
typedef struct { double x0_cm, x1_cm, y_cm[DYE_SECTIONS], width_cm[DYE_SECTIONS]; } DyeStripe;
static const DyeStripe dye_stripes[DYE_STRIPES] = {
    /* risca 1 da fotografia (de cima para baixo) */
    {4.50, 49.52,
     {5.05, 5.05, 5.05, 5.14, 4.94, 5.08, 5.18, 5.22, 5.06, 5.14, 5.31, 5.13, 5.23, 5.29, 5.35, 5.41, 5.47, 5.60, 5.79, 5.84, 5.74, 5.99, 6.12, 6.05, 6.14, 6.20},
     {0.70, 0.70, 0.70, 0.59, 0.44, 0.44, 0.44, 0.37, 0.44, 0.51, 0.37, 0.44, 0.37, 0.44, 0.51, 0.59, 0.66, 0.37, 0.37, 0.37, 0.37, 0.30, 0.30, 0.30, 0.30, 0.30}},
    /* risca 2 da fotografia (de cima para baixo) */
    {5.23, 49.52,
     {6.67, 6.67, 6.67, 6.67, 6.77, 6.80, 6.91, 7.07, 6.96, 6.96, 7.00, 6.98, 7.02, 7.05, 7.08, 7.12, 7.15, 7.12, 7.17, 7.17, 7.15, 7.13, 7.36, 7.36, 7.47, 7.41},
     {0.51, 0.51, 0.51, 0.51, 0.66, 0.66, 0.59, 0.51, 0.44, 0.44, 0.37, 0.44, 0.44, 0.44, 0.44, 0.44, 0.44, 0.37, 0.30, 0.30, 0.30, 0.33, 0.37, 0.33, 0.44, 0.55}},
    /* risca 3 da fotografia (de cima para baixo) */
    {6.70, 49.89,
     {8.16, 8.16, 8.16, 8.16, 8.33, 8.63, 8.43, 8.33, 8.43, 8.38, 8.44, 8.57, 8.56, 8.54, 8.49, 8.44, 8.52, 8.43, 8.61, 8.48, 8.45, 8.54, 8.55, 8.62, 8.80, 9.00},
     {0.88, 0.88, 0.88, 0.88, 0.95, 0.73, 0.88, 0.44, 0.81, 0.51, 0.51, 0.51, 0.44, 0.44, 0.44, 0.51, 0.51, 0.44, 0.37, 0.51, 0.51, 0.48, 0.44, 0.37, 0.51, 0.59}},
    /* risca 4 da fotografia (de cima para baixo) */
    {9.26, 49.52,
     {9.89, 9.89, 9.89, 9.89, 9.89, 9.89, 9.97, 9.77, 9.89, 10.01, 10.06, 10.07, 10.11, 10.08, 10.05, 10.08, 10.04, 9.95, 10.08, 10.08, 10.08, 10.05, 10.06, 10.29, 10.37, 10.47},
     {0.81, 0.81, 0.81, 0.81, 0.81, 0.81, 0.77, 0.66, 0.51, 0.66, 0.59, 0.51, 0.59, 0.51, 0.44, 0.51, 0.51, 0.44, 0.44, 0.48, 0.51, 0.59, 0.66, 0.44, 0.59, 0.70}},
    /* risca 5 da fotografia (de cima para baixo) */
    {14.39, 49.89,
     {11.61, 11.61, 11.61, 11.61, 11.61, 11.61, 11.61, 11.61, 11.70, 11.89, 11.83, 11.77, 11.84, 11.91, 11.89, 11.86, 11.90, 11.81, 11.73, 11.78, 11.87, 11.94, 11.88, 11.86, 11.91, 12.05},
     {0.88, 0.88, 0.88, 0.88, 0.88, 0.88, 0.88, 0.88, 0.66, 0.66, 0.81, 0.66, 0.66, 0.66, 0.51, 0.59, 0.59, 0.59, 0.59, 0.59, 0.59, 0.59, 0.66, 0.66, 0.66, 0.88}},
    /* risca 6 da fotografia (de cima para baixo) */
    {11.82, 48.06,
     {13.04, 13.04, 13.04, 13.04, 13.04, 13.04, 13.04, 12.97, 12.87, 12.91, 12.85, 12.86, 12.70, 12.65, 12.66, 12.77, 12.77, 12.73, 12.72, 12.87, 12.93, 12.98, 12.91, 13.08, 13.14, 13.14},
     {0.73, 0.73, 0.73, 0.73, 0.73, 0.73, 0.73, 0.73, 0.66, 0.59, 0.59, 0.66, 0.51, 0.59, 0.62, 0.59, 0.51, 0.51, 0.51, 0.51, 0.51, 0.51, 0.59, 0.59, 0.73, 0.73}},
    /* risca 7 da fotografia (de cima para baixo) */
    {9.26, 49.89,
     {14.55, 14.55, 14.55, 14.55, 14.55, 14.55, 14.37, 14.28, 14.08, 14.08, 13.96, 14.08, 14.13, 14.18, 14.15, 14.06, 13.99, 13.93, 13.96, 13.98, 14.03, 14.23, 14.36, 14.38, 14.36, 14.50},
     {1.00, 1.00, 1.00, 1.00, 1.00, 1.00, 0.77, 0.73, 0.84, 0.66, 0.77, 0.66, 0.66, 0.66, 0.59, 0.59, 0.59, 0.59, 0.66, 0.70, 0.66, 0.59, 0.66, 0.59, 0.70, 0.73}},
    /* risca 8 da fotografia (de cima para baixo) */
    {4.14, 49.89,
     {16.85, 16.85, 16.85, 16.83, 16.46, 16.19, 15.93, 16.05, 16.03, 16.06, 15.98, 15.93, 15.97, 15.90, 15.79, 15.67, 15.62, 15.63, 15.64, 15.56, 15.49, 15.49, 15.58, 15.76, 15.99, 16.20},
     {0.44, 0.44, 0.44, 0.66, 0.81, 0.81, 0.88, 0.81, 0.81, 0.81, 0.81, 0.81, 0.77, 0.73, 0.73, 0.81, 0.81, 0.70, 0.73, 0.73, 0.73, 0.66, 0.66, 0.66, 0.73, 0.81}},
    /* risca 9 da fotografia (de cima para baixo) */
    {3.40, 49.16,
     {18.62, 18.62, 18.62, 18.64, 18.54, 18.46, 18.45, 18.35, 18.37, 18.23, 18.21, 17.94, 18.06, 18.08, 18.13, 18.00, 17.89, 17.87, 17.99, 17.95, 17.95, 17.90, 17.97, 18.02, 18.07, 18.10},
     {1.00, 1.00, 1.00, 0.88, 0.92, 0.92, 0.92, 0.73, 0.73, 0.73, 0.73, 0.95, 0.73, 0.73, 0.66, 0.66, 0.66, 0.70, 0.66, 0.70, 0.73, 0.70, 0.59, 0.59, 0.73, 0.95}},
    /* risca 10 da fotografia (de cima para baixo) */
    {3.40, 49.52,
     {21.25, 21.25, 21.25, 21.22, 21.02, 20.95, 20.70, 20.85, 20.80, 20.61, 20.70, 20.67, 20.62, 20.57, 20.63, 20.66, 20.66, 20.69, 20.70, 20.86, 20.81, 20.75, 20.75, 20.75, 20.75, 20.75},
     {0.88, 0.88, 0.88, 0.81, 0.73, 0.51, 0.70, 0.59, 0.77, 0.95, 0.73, 0.66, 0.59, 0.51, 0.59, 0.59, 0.59, 0.51, 0.51, 0.59, 0.59, 0.73, 0.73, 0.73, 0.73, 0.73}}
};

static void initialize_state(State *s, Disk disk)
{
    memset(s,0,sizeof(*s));
    const double initial_u=speed_at(0.0);
    for (int j=disk.y0; j<=disk.y1; ++j)
        for (int i=disk.x0; i<=disk.x1; ++i)
            if (inside(disk,i,j)) s->u[cell(i,j)]=initial_u;

    const double h_cm=100.0*h_cell, section=50.0/(DYE_SECTIONS-1);
    for (int i=1; i<=NX; ++i) {
        const double x=(i-0.5)*h_cm;
        const double pos=fmin((double)(DYE_SECTIONS-1)-1e-9,x/section);
        const int left=(int)pos;
        const double mix=pos-left;
        for (int k=0; k<DYE_STRIPES; ++k) {
            const DyeStripe *f=&dye_stripes[k];
            if (x<f->x0_cm || x>f->x1_cm) continue;
            const double y=f->y_cm[left]+mix*(f->y_cm[left+1]-f->y_cm[left]);
            const double width=f->width_cm[left]+mix*(f->width_cm[left+1]-f->width_cm[left]);
            const int j0=(int)fmax(1.0,ceil((y-0.5*width)/h_cm+0.5));
            const int j1=(int)fmin((double)NY,floor((y+0.5*width)/h_cm+0.5));
            for (int j=j0; j<=j1; ++j)
                if (!inside(disk,i,j)) s->d[cell(i,j)]=initial_dye;
        }
    }
}

/* Mascaras de faces, incluindo ambas as componentes no no-slip. */
static void build_boundary(Disk p)
{
    for (int j=1; j<=NY; ++j) {
        for (int i=1; i<=NX; ++i) {
            const int k=cell(i,j);
            unsigned char b=0, a=0;
            if (inside(p,i,j)) {
                boundary[k]=SOLID; disk_faces[k]=0;
                continue;
            }
            if (i==1) b|=WEST;
            if (i==NX) b|=EAST;
            if (j==1) b|=SOUTH;
            if (j==NY) b|=NORTH;
            if (inside(p,i-1,j)) a|=WEST;
            if (inside(p,i+1,j)) a|=EAST;
            if (inside(p,i,j-1)) a|=SOUTH;
            if (inside(p,i,j+1)) a|=NORTH;
            boundary[k]=(unsigned char)(b|a);
            disk_faces[k]=a;
        }
    }
}

/* Distancia, em vizinhos por face, ate agua que continua livre. A busca so
 * atravessa celulas que eram agua. O percurso inverso da fila esvazia
 * primeiro as mais profundas. Nenhuma parcela vai para o exterior, para o
 * solido anterior ou para uma celula que vai continuar coberta. */
static int persistent_water(int k, Disk old, Disk now)
{
    const int i=k%STRIDE, j=k/STRIDE;
    return in_box(i,j) && !inside(old,i,j) && !inside(now,i,j);
}
/* A concentracao maxima inicial e 1. Depositar toda
 * a parcela numa celula ja saturada produziria picos e faria a adveccao
 * posterior replicar esses picos. A capacidade que falta e procurada em
 * aneis de agua ligados por faces. Na ultima camada a parcela e dividida
 * proporcionalmente ao espaco disponivel. Nenhum excesso e descartado.
 * Uma celula destapada tambem pode receber corante por um caminho de agua
 * que contorne a esfera na mascara de destino. */
static double deposit(double *d, int seed, Disk now, double amount)
{
    static int visited[COUNT], queue[COUNT], visit=0;
    if (amount==0.0) return 0.0;
    if (amount<=1.0-d[seed]) {
        const double before=d[seed];
        d[seed]+=amount;
        return d[seed]-before;
    }
    ++visit;
    visited[seed]=visit; queue[0]=seed;
    int start=0, end=1;
    double remaining=amount, actual=0.0;
    while (start<end) {
        double room=0.0;
        for (int a=start; a<end; ++a) room+=fmax(0.0,1.0-d[queue[a]]);
        if (room>0.0) {
            const double fraction=fmin(1.0,remaining/room);
            double added=0.0;
            for (int a=start; a<end; ++a) {
                const int k=queue[a];
                const double before=d[k];
                if (before<1.0) {
                    d[k]=fraction==1.0 ? 1.0 : before+fraction*(1.0-before);
                    added+=d[k]-before;
                }
            }
            actual+=added;
            if (room>=remaining) return actual;
            remaining-=added;
            if (remaining<=0.0) return actual;
        }
        int next=end;
        for (int a=start; a<end; ++a) for (int s=0; s<4; ++s) {
            const int k=queue[a]+dir[s], i=k%STRIDE, j=k/STRIDE;
            if (visited[k]!=visit && in_box(i,j) && !inside(now,i,j)) {
                visited[k]=visit; queue[next++]=k;
            }
        }
        start=end; end=next;
    }
    if (remaining>0.0) fail("o fluido acessivel nao tem capacidade para o corante deslocado");
    return actual;
}
static void redistribute(double *d, Disk old, Disk now)
{
    if (old.x0==now.x0) return;
    int queue[DIAMETER*DIAMETER], head=0, tail=0, donors=0;
    double removed=0.0, delivered=0.0;
    for (int j=now.y0; j<=now.y1; ++j) {
        for (int i=now.x0; i<=now.x1; ++i) {
            if (!inside(now,i,j)) continue;
            const int k=cell(i,j);
            layer[k]=-1;
            if (inside(old,i,j)) { layer[k]=-2; continue; }
            ++donors;
            removed+=d[k];
            for (int b=0; b<4; ++b) {
                if (persistent_water(k+dir[b],old,now)) {
                    layer[k]=1; queue[tail++]=k; break;
                }
            }
        }
    }
    while (head<tail) {
        const int k=queue[head++];
        for (int b=0; b<4; ++b) {
            const int q=k+dir[b];
            if (inside(now,q%STRIDE,q/STRIDE) && layer[q]==-1) {
                layer[q]=layer[k]+1; queue[tail++]=q;
            }
        }
    }
    if (tail!=donors) fail("celula coberta sem caminho para o fluido");
    while (tail) {
        const int k=queue[--tail];
        int dest[4], n=0;
        for (int b=0; b<4; ++b) {
            const int q=k+dir[b];
            if (layer[k]==1 ? persistent_water(q,old,now)
                : (inside(now,q%STRIDE,q/STRIDE) && layer[q]==layer[k]-1))
                dest[n++]=q;
        }
        if (!n) fail("destino da redistribuicao em falta");
        const double amount=d[k], share=amount/n;
        double left=amount;
        d[k]=0.0;
        for (int b=0; b<n; ++b) {
            const double part=(b+1==n) ? left : share;
            const int q=dest[b];
            if (layer[k]==1) delivered+=deposit(d,q,now,part);
            else d[q]+=part;
            left-=part;
        }
    }
    const double error=fabs(removed-delivered);
    if (!isfinite(error) || error>2e-11*(1.0+removed))
        fail("o balanco local do corante falhou");
    if (error>max_remap_error) max_remap_error=error;
}

/* Euler implicito de Stam: (I - dt*coeficiente*Laplaciano) q_novo = q_antigo.
 * Cada vizinho de agua tem peso 1. Numa face solida o corante tem fluxo
 * nulo. Para a velocidade, q_fantasma = 2*q_parede - q_centro: a parede
 * entra com peso 2, e a media na face e a velocidade prescrita. */
static void diffuse(const double *input, double *result, Component c,
                    double coefficient, double dt, double wall_u)
{
    const double h=h_cell, a=coefficient*dt/(h*h);
    const double interior_diagonal=1.0+4.0*a;
    memcpy(result,input,sizeof(double)*COUNT);
    for (int pass=0; pass<DIFFUSION_SWEEPS; ++pass) {
        for (int j=1; j<=NY; ++j) for (int i=1; i<=NX; ++i) {
            const int k=cell(i,j);
            const unsigned char b=boundary[k];
            if (!b) {
                const double sum=result[k-1]+result[k+1]+result[k-STRIDE]+result[k+STRIDE];
                result[k]=(input[k]+a*sum)/interior_diagonal;
            } else if (b==SOLID) {
                result[k]=(c==VX ? wall_u : 0.0);
            } else {
                double sum=0.0;
                int weight=0;
                for (int s=0; s<4; ++s) {
                    if (!(b&bit[s])) {
                        sum+=result[k+dir[s]];
                        ++weight;
                    } else if (c!=DYE) {
                        if (c==VX && (disk_faces[k]&bit[s])) sum+=2.0*wall_u;
                        weight+=2;
                    }
                }
                result[k]=(input[k]+a*sum)/(1.0+a*weight);
            }
        }
    }
}

/* h*div(u,v), usando a mesma face com sinais opostos nas celulas vizinhas. */
static double net_face_velocity(int i, int j)
{
    const int east=xface(i,j), north=yface(i,j);
    return (face_u[east]-face_u[east-1])+(face_v[north]-face_v[north-NX]);
}

/* Velocidades provisorias nas faces. O eixo x aponta para a direita e o y
 * para cima. No interior da esfera, prolonga-se a velocidade rigida. */
static void project(double *u, double *v, const double *c, double wall_u,
                    double *potential, int sweeps)
{
    for (int j=1; j<=NY; ++j) {
        face_u[xface(0,j)]=face_u[xface(NX,j)]=0.0;
        for (int i=1; i<NX; ++i) {
            const int k=cell(i,j);
            face_u[xface(i,j)]=(boundary[k]==SOLID || boundary[k+1]==SOLID)
                               ? wall_u : 0.5*(u[k]+u[k+1]);
        }
    }
    for (int i=1; i<=NX; ++i) face_v[yface(i,0)]=face_v[yface(i,NY)]=0.0;
    for (int j=1; j<NY; ++j) for (int i=1; i<=NX; ++i) {
        const int k=cell(i,j);
        face_v[yface(i,j)]=(boundary[k]==SOLID || boundary[k+STRIDE]==SOLID)
                           ? 0.0 : 0.5*(v[k]+v[k+STRIDE]);
    }

    /* phi e o potencial escalado por dt/(rho_agua*h). A velocidade normal
     * corrigida e u_face - beta_face*(phi_vizinha-phi_celula). Na mesma
     * malha uniforme, rho_face e a media das massas volumicas nos centros.
     * Uma face prescrita conserva a velocidade e tem peso zero no operador. */
    for (int j=1; j<=NY; ++j) for (int i=1; i<=NX; ++i) {
        const int k=cell(i,j);
        const unsigned char b=boundary[k];
        const double rho=mixture_density(c[k]);
        weight_east[k]=(b&(SOLID|EAST)) ? 0.0
                      : 2.0*rho_water/(rho+mixture_density(c[k+1]));
        weight_north[k]=(b&(SOLID|NORTH)) ? 0.0
                       : 2.0*rho_water/(rho+mixture_density(c[k+STRIDE]));
    }
    for (int j=1; j<=NY; ++j) for (int i=1; i<=NX; ++i) {
        const int k=cell(i,j);
        const double diagonal=weight_east[k-1]+weight_east[k]+
                              weight_north[k-STRIDE]+weight_north[k];
        inverse_diagonal[k]=(diagonal>0.0) ? 1.0/diagonal : 0.0;
        rhs[k]=(boundary[k]==SOLID) ? 0.0 : -net_face_velocity(i,j);
    }
    /* O potencial desta projecao conserva a solucao do passo anterior. */
    for (int pass=0; pass<sweeps; ++pass) {
        for (int j=1; j<=NY; ++j) for (int i=1; i<=NX; ++i) {
            const int k=cell(i,j);
            if (inverse_diagonal[k]==0.0) continue;
            const double sum=rhs[k]+weight_east[k-1]*potential[k-1]
                                   +weight_east[k]*potential[k+1]
                                   +weight_north[k-STRIDE]*potential[k-STRIDE]
                                   +weight_north[k]*potential[k+STRIDE];
            potential[k]=sum*inverse_diagonal[k];
        }
    }
    for (int j=1; j<=NY; ++j) for (int i=1; i<=NX; ++i) {
        const int k=cell(i,j);
        const unsigned char b=boundary[k];
        if (b==SOLID) continue;
        if (!(b&EAST))  face_u[xface(i,j)]-=weight_east[k]*(potential[k+1]-potential[k]);
        if (!(b&NORTH)) face_v[yface(i,j)]-=weight_north[k]*(potential[k+STRIDE]-potential[k]);
    }
    /* Todas as faces estao corrigidas antes de reconstruir os centros. */
    for (int j=1; j<=NY; ++j) for (int i=1; i<=NX; ++i) {
        const int k=cell(i,j);
        if (boundary[k]==SOLID) { u[k]=wall_u; v[k]=0.0; continue; }
        const int east=xface(i,j), north=yface(i,j);
        u[k]=0.5*(face_u[east-1]+face_u[east]);
        v[k]=0.5*(face_v[north-NX]+face_v[north]);
    }
}

/* Restringe [a,b] aos instantes em que o segmento esta entre lo e hi. */
static int slab(double x, double dx, double lo, double hi, double *a, double *b)
{
    if (dx==0.0) return x>=lo && x<=hi;
    double s=(lo-x)/dx, t=(hi-x)/dx;
    if (s>t) { double z=s; s=t; t=z; }
    if (s>*a) *a=s;
    if (t<*b) *b=t;
    return *a<=*b;
}
static int hits_disk(Disk p, double x, double y, double dx, double dy, double *at)
{
    const double xl=p.x0-0.5, xr=p.x1+0.5, yb=p.y0-0.5, yt=p.y1+0.5;
    if ((x<xl && x+dx<xl) || (x>xr && x+dx>xr) ||
        (y<yb && y+dy<yb) || (y>yt && y+dy>yt)) return 0;
    double enter=0.0, leave=1.0;
    if (!slab(x,dx,xl,xr,&enter,&leave) || !slab(y,dy,yb,yt,&enter,&leave)) return 0;
    /* A caixa apenas limita a procura. Testa-se a faixa ocupada em cada
     * linha tocada pelo segmento, incluindo as duas linhas num canto. */
    const double ya=y+enter*dy, yb_line=y+leave*dy;
    int lo=(int)ceil(fmin(ya,yb_line)-0.5), hi=(int)floor(fmax(ya,yb_line)+0.5);
    if (lo<p.y0) lo=p.y0;
    if (hi>p.y1) hi=p.y1;
    int hit=0;
    double first=leave;
    for (int j=lo; j<=hi; ++j) {
        const int inset=row_inset[j-p.y0];
        double a=enter, b=leave;
        if (slab(y,dy,j-0.5,j+0.5,&a,&b) &&
            slab(x,dx,xl+inset,xr-inset,&a,&b) && a<=first) {
            first=a;
            hit=1;
        }
    }
    if (hit) *at=first;
    return hit;
}

/* Retrocesso desde o centro (i,j). wall: 0 livre, 1 exterior, 2 esfera.
 * O pequeno recuo mantem o ponto do lado do fluido ao tocar numa face. */
static int departure(int i, int j, double dx, double dy, Disk p,
                     double *x, double *y)
{
    double t=1.0, tp;
    int wall=0;
    if (i+dx<=0.5) { t=(0.5-i)/dx; wall=1; }
    if (i+dx>=NX+0.5) { t=(NX+0.5-i)/dx; wall=1; }
    if (j+dy<=0.5 && (0.5-j)/dy<=t) { t=(0.5-j)/dy; wall=1; }
    if (j+dy>=NY+0.5 && (NY+0.5-j)/dy<=t) { t=(NY+0.5-j)/dy; wall=1; }
    if (hits_disk(p,i,j,dx,dy,&tp) && tp<=t) { t=tp; wall=2; }
    if (wall) t=fmax(0.0,t-1e-7/(1.0+fabs(dx)+fabs(dy)));
    *x=i+t*dx; *y=j+t*dy;
    return wall;
}

/* Vizinho fantasma de velocidade para interpolar entre um centro e a
 * parede. Para o corante, so os centros de agua visiveis dao amostras. */
static int donor(const double *field, int i, int j, double x, double y,
                 Disk p, Component c, double wall_u, double *value)
{
    int a=i, b=j;
    const int outer=!in_box(i,j), solid=inside(p,i,j);
    if (!outer && !solid) {
        double hit;
        if (hits_disk(p,x,y,i-x,j-y,&hit)) return 0;
        *value=field[cell(i,j)];
        return 1;
    }
    if (c==DYE) return 0;
    if (outer) {
        if (a<1) a=1; else if (a>NX) a=NX;
        if (b<1) b=1; else if (b>NY) b=NY;
    } else {
        /* O doador esta num dos quatro centros em torno de (x,y).
         * Espelhar atraves de cada face exposta que olha para a amostra.
         * Num canto convexo podem estar expostas ambas as faces; um doador
         * inteiramente escondido permanece solido e e excluido abaixo. */
        const int water_i=(int)floor(x+0.5), water_j=(int)floor(y+0.5);
        if (water_i!=i && !inside(p,water_i,j)) a=water_i;
        if (water_j!=j && !inside(p,i,water_j)) b=water_j;
    }
    if (!in_box(a,b) || inside(p,a,b)) return 0;
    *value=2.0*((solid && c==VX) ? wall_u : 0.0)-field[cell(a,b)];
    return 1;
}

/* Interpolacao bilinear num quadrado de quatro centros de agua. */
static double bilinear(const double *q, double fx, double fy)
{
    return (1-fy)*((1-fx)*q[0]+fx*q[1])+fy*((1-fx)*q[STRIDE]+fx*q[STRIDE+1]);
}

static double sample_boundary(const double *field, double x, double y, int origin,
                              Disk p, Component c, double wall_u)
{
    const int i=(int)x, j=(int)y;
    const double fx=x-i, fy=y-j;
    double sum=0.0, weight=0.0;
    for (int b=0; b<2; ++b) for (int a=0; a<2; ++a) {
        const double w=(a ? fx : 1-fx)*(b ? fy : 1-fy);
        double v;
        if (w>0 && donor(field,i+a,j+b,x,y,p,c,wall_u,&v)) {
            sum+=w*v; weight+=w;
        }
    }
    return weight>0.0 ? sum/weight : field[origin];
}

/* MacCormack semi-Lagrangiano (Selle et al.): predizer com +dt, transportar
 * a previsao de volta com -dt e corrigir metade do erro da ida e volta.
 * O campo transportador e a geometria sao os mesmos nos dois percursos. */
static void advect_maccormack(const double *src, double *out, const double *u, const double *v,
                              double dt, Disk p, Component c, double wall_u)
{
    const double scale=-dt/h_cell;
    for (int j=1; j<=NY; ++j) for (int i=1; i<=NX; ++i) {
        const int k=cell(i,j);
        forward_base[k]=0;
        if (boundary[k]==SOLID) { predictor[k]=(c==VX ? wall_u : 0.0); continue; }
        double x, y;
        const int wall=departure(i,j,scale*u[k],scale*v[k],p,&x,&y);
        if (wall && c!=DYE) {
            predictor[k]=(wall==2 && c==VX) ? wall_u : 0.0;
            continue;
        }
        const int ix=(int)x, iy=(int)y;
        const int base=cell(ix,iy);
        if (ix>=1 && ix<NX && iy>=1 && iy<NY &&
            boundary[base]!=SOLID && boundary[base+1]!=SOLID &&
            boundary[base+STRIDE]!=SOLID && boundary[base+STRIDE+1]!=SOLID) {
            predictor[k]=bilinear(src+base,x-ix,y-iy);
            if (!wall) forward_base[k]=base;
        } else {
            predictor[k]=sample_boundary(src,x,y,k,p,c,wall_u);
        }
    }

    for (int j=1; j<=NY; ++j) for (int i=1; i<=NX; ++i) {
        const int k=cell(i,j), base=forward_base[k];
        out[k]=predictor[k];
        if (!base) continue;
        double x, y;
        if (departure(i,j,-scale*u[k],-scale*v[k],p,&x,&y)) continue;
        const int ix=(int)x, iy=(int)y, back=cell(ix,iy);
        /* Se algum dos quatro valores do retorno veio de uma fronteira,
         * a ida e volta nao e reversivel. Conserva-se a previsao de Stam.
         * Os indices fantasma ficam a zero em forward_base. */
        if (!forward_base[back] || !forward_base[back+1] ||
            !forward_base[back+STRIDE] || !forward_base[back+STRIDE+1]) continue;
        const double returned=bilinear(predictor+back,x-ix,y-iy);
        const double corrected=predictor[k]+0.5*(src[k]-returned);
        /* Limites locais dos quatro doadores originais, por componente. */
        const double *q=src+base;
        const double low=fmin(fmin(q[0],q[1]),fmin(q[STRIDE],q[STRIDE+1]));
        const double high=fmax(fmax(q[0],q[1]),fmax(q[STRIDE],q[STRIDE+1]));
        out[k]=fmax(low,fmin(high,corrected));
    }
}

/* O indice e o do fim do passo. As janelas cobrem [0,0.5] e [5.8,6.3] s:
 * passos 1--25 e 291--315, incluindo a projecao do instante da paragem. */
static int transient_step(int step)
{
    return step<=TRANSIENT_STEPS ||
           (step>MOVE_STEPS-TRANSIENT_STEPS && step<=MOVE_STEPS);
}

static double dye_integral(const double *d)
{
    double total=0.0;
    for (int j=1; j<=NY; ++j) for (int i=1; i<=NX; ++i) total+=d[cell(i,j)];
    return total*h_cell*h_cell;
}

/* Correcao global: multiplica todas as concentracoes pelo mesmo fator para
 * que o integral volte a ser dye_reference. As celulas solidas tem c = 0. */
static void global_correction(double *d, double current)
{
    global_factor=1.0;
    if (!(current>0.0) || !(dye_reference>0.0)) return;
    global_factor=dye_reference/current;
    for (int j=1; j<=NY; ++j) for (int i=1; i<=NX; ++i) d[cell(i,j)]*=global_factor;
}

static void advance(const State *old, State *next, Disk before, Disk mid, Disk after,
                    double dt, double wall_u, double end_speed, int sweeps, double dc[DC_ROWS])
{
    memcpy(next,old,sizeof(*next));
    dc[DC_BEGIN]=dye_integral(old->d);
    redistribute(next->d,before,mid);
    const double after_mid=dye_integral(next->d);
    dc[DC_SOURCE]=0.0;
    dc[DC_REMAP_MID]=after_mid-dc[DC_BEGIN];
    /* Uma celula destapada herda a velocidade que a esfera lhe impunha.
     * O seu corante vem do transporte na agua, incluindo a redistribuicao. */
    build_boundary(mid);
    diffuse(next->u,visc_u,VX,nu,dt,wall_u);
    diffuse(next->v,visc_v,VY,nu,dt,wall_u);
    project(visc_u,visc_v,next->d,wall_u,potential_first,sweeps);
    advect_maccormack(visc_u,next->u,visc_u,visc_v,dt,mid,VX,wall_u);
    advect_maccormack(visc_v,next->v,visc_u,visc_v,dt,mid,VY,wall_u);
    /* Transferir todo o corante coberto antes de fechar a geometria final.
     * Nas celulas agora destapadas, a velocidade provisoria e a da esfera
     * a meio do passo. A projecao final inclui essas celulas no fluido. */
    redistribute(next->d,mid,after);
    const double before_diffusion=dye_integral(next->d);
    dc[DC_REMAP_END]=before_diffusion-after_mid;
    build_boundary(after);
    project(next->u,next->v,next->d,end_speed,potential_second,sweeps);
    diffuse(next->d,dye_tmp,DYE,diffusivity,dt,end_speed);
    const double after_diffusion=dye_integral(dye_tmp);
    dc[DC_DIFFUSION]=after_diffusion-before_diffusion;
    advect_maccormack(dye_tmp,next->d,next->u,next->v,dt,after,DYE,end_speed);
    const double advected=dye_integral(next->d);
    dc[DC_ADVECTION]=advected-after_diffusion;
    /* Correcao global, antes do campo de velocidade do passo seguinte. */
    global_correction(next->d,advected);
    dc[DC_END]=dye_integral(next->d);
    dc[DC_GLOBAL]=dc[DC_END]-advected;
}

/* MAT v5 sem compressao, inteiros em little endian. Cada imagem e uma
 * variavel autonoma para o Scilab poder le-la com memoria constante. */
static void put_bytes(const void *p, size_t size)
{
    if (size && fwrite(p,1,size,output)!=size) fail("escrita do ficheiro MAT (espaco livre?)");
}
static void put_u32(uint32_t n) { put_bytes(&n,4); }
static uint32_t aligned8(uint32_t n) { return (n+7u)&~7u; }
static void pad(uint32_t n)
{
    static const unsigned char zero[8]={0};
    put_bytes(zero,aligned8(n)-n);
}
static void tag(uint32_t type, uint32_t bytes) { put_u32(type); put_u32(bytes); }
static void mat_header(void)
{
    unsigned char h[128]={0};
    const char title[]="MATLAB 5.0 MAT-file, Simulacao 2D de uma esfera em agua";
    memset(h,' ',116); memcpy(h,title,strlen(title));
    h[124]=0; h[125]=1; h[126]='I'; h[127]='M';
    put_bytes(h,sizeof(h));
}
static void matrix_header(const char *name, uint32_t cls, uint32_t type,
                          const uint32_t *dims, uint32_t rank, uint32_t bytes)
{
    const uint32_t len=(uint32_t)strlen(name), dbytes=4u*rank;
    const uint32_t payload=16u+8u+aligned8(dbytes)+8u+aligned8(len)+8u+aligned8(bytes);
    tag(14,payload);                         /* miMATRIX */
    tag(6,8); put_u32(cls); put_u32(0);      /* array flags */
    tag(5,dbytes); put_bytes(dims,dbytes); pad(dbytes);
    tag(1,len); put_bytes(name,len); pad(len);
    tag(type,bytes);
}

/* Executavel pelo utilizador no Scilab. O MAT guarda estas linhas como um
 * vetor de strings. As setas usam uma escala fixa de 0.12 segundos; apenas
 * a visualizacao amostra os vetores. A saturacao da cor nao altera os dados. */
static const char *const viewer[]={
    "fd=matfile_open('esfera_50x25_v3_rho_global.mat','r');",
    "if fd<0 then error('Abra no Scilab a pasta de esfera_50x25_v3_rho_global.mat.'); end",
    "try",
    "[nome,tmp]=matfile_varreadnext(fd);",
    "[nome,info]=matfile_varreadnext(fd);",
    "if nome<>'info' then error('Cabecalho MAT inesperado.'); end",
    "fig=scf(); fig.figure_name='Esfera em 2D - corante e velocidade da agua';",
    "z=(0:127)'/127; fig.color_map=[1-0.88*z,1-0.68*z,1-0.32*z;0.16,0.16,0.16;0.85,0.23,0.05];",
    "ax=gca(); ax.data_bounds=[0,0;50,25]; ax.isoview='on'; ax.box='on'; ax.axes_visible='on';",
    "xlabel('x (cm)'); ylabel('y (cm)');",
    "setas=[]; realtimeinit(1/30);",
    "for k=1:size(info,2)",
    "    if ~is_handle_valid(fig) then break; end",
    "    [nome,F]=matfile_varreadnext(fd);",
    "    if nome<>msprintf('F%03d',k) then error('Imagem MAT em falta.'); end",
    "    nx=size(F,1); ny=size(F,2); hc=100*info(7,k)/nx; gx=12:24:nx; gy=12:24:ny;",
    "    [X,Y]=ndgrid((gx-0.5)*hc,(gy-0.5)*hc); U=F(gx,gy,1); V=F(gx,gy,2);",
    "    cx=(info(2,k)+info(3,k))/2; cy=(info(4,k)+info(5,k))/2; r=(info(3,k)-info(2,k)+1)/2;",
    "    [ig,jg]=ndgrid(gx,gy); solido=(ig-cx).^2+(jg-cy).^2<=r^2; U(solido)=0; V(solido)=0;",
    "    ind=1+round(127*min(1,max(0,F(:,:,3))));",
    "    [I,J]=ndgrid(info(2,k):info(3,k),info(4,k):info(5,k)); disco=find((I-cx).^2+(J-cy).^2<=r^2);",
    "    ind(I(disco)+(J(disco)-1)*nx)=129;",
    "    pix=ind(:,$:-1:1)'; drawlater();",
    "    if k>1 then delete(im); end",
    "    Matplot1(pix,[0,0,nx*hc,ny*hc]); im=gce();",
    "    if size(setas,'*')>0 then delete(setas); setas=[]; end",
    "    sel=find(U.^2+V.^2>1e-12);",
    "    if size(sel,'*')>0 then",
    "        ox=matrix(X(sel),1,-1); oy=matrix(Y(sel),1,-1);",
    "        dx=12*matrix(U(sel),1,-1); dy=12*matrix(V(sel),1,-1);",
    "        xarrows([ox;ox+dx],[oy;oy+dy],0.15,130); setas=gce();",
    "    end",
    "    ax.title.text=msprintf('t = %.2f s    |    Setas: deslocamento em 0.12 s',info(1,k));",
    "    drawnow(); realtime(k-1);",
    "end",
    "catch",
    "    msg=lasterror(); matfile_close(fd); error(msg);",
    "end",
    "matfile_close(fd);"
};
static void write_viewer(void)
{
    const uint32_t rows=(uint32_t)(sizeof(viewer)/sizeof(viewer[0]));
    uint32_t cols=0;
    for (uint32_t r=0; r<rows; ++r) {
        const uint32_t len=(uint32_t)strlen(viewer[r]);
        if (len>cols) cols=len;
    }
    const uint32_t dims[2]={rows,cols}, bytes=2u*rows*cols;
    matrix_header("animar",4,4,dims,2,bytes);  /* mxCHAR, miUINT16 */
    for (uint32_t c=0; c<cols; ++c) for (uint32_t r=0; r<rows; ++r) {
        const uint16_t ch=(c<strlen(viewer[r])) ? (uint16_t)viewer[r][c] : 32;
        put_bytes(&ch,sizeof(ch));
    }
    pad(bytes);
}

static void write_metadata(void)
{
    const uint32_t dims[2]={7,FRAMES};
    matrix_header("info",6,9,dims,2,7u*FRAMES*8u); /* mxDOUBLE, miDOUBLE */
    for (int f=1; f<=FRAMES; ++f) {
        const double t=(double)f/FPS;
        const Disk p=disk_at(t);
        const double info[]={t,p.x0,p.x1,p.y0,p.y1,speed_at(t),box_x};
        put_bytes(info,sizeof(info));
    }
}

/* Manter animar, info e todas as imagens consecutivas para os leitores
 * existentes. Os campos de faces sao acrescentados a seguir, passo a passo.
 * fpos_t guarda posicoes mesmo para la dos 2 GB no executavel Windows. */
static void reserve_frames(void)
{
    const uint32_t dims[3]={NX,NY,3};
    for (int f=1; f<=FRAMES; ++f) {
        char name[16];
        snprintf(name,sizeof(name),"F%03d",f);
        matrix_header(name,6,9,dims,3,(uint32_t)sizeof(frame_data));
        if (fgetpos(output,&frame_positions[f-1]) ||
            fseek(output,(long)sizeof(frame_data),SEEK_CUR))
            fail("reserva de espaco para as imagens MAT");
    }
}

static void write_faces(int step, Disk p, double wall_u)
{
    const uint32_t xdims[2]={NX+1,NY}, ydims[2]={NX,NY+1};
    char name[16];
    snprintf(name,sizeof(name),"Ux%03d",step);
    matrix_header(name,6,9,xdims,2,(uint32_t)sizeof(face_u));
    put_bytes(face_u,sizeof(face_u));
    snprintf(name,sizeof(name),"Vy%03d",step);
    matrix_header(name,6,9,ydims,2,(uint32_t)sizeof(face_v));
    put_bytes(face_v,sizeof(face_v));

    const double h=h_cell;
    const int cut=(p.x0+p.x1)/2;
    double flow=0.0, sum_sq=0.0, peak=0.0, surface_peak=0.0;
    int wet_cells=0, blocked_faces=0;
    for (int j=1; j<=NY; ++j) {
        if (inside(p,cut,j) || inside(p,cut+1,j)) ++blocked_faces;
        else flow+=face_u[xface(cut,j)];
        for (int i=1; i<=NX; ++i) {
            if (inside(p,i,j)) continue;
            ++wet_cells;
            const double div=net_face_velocity(i,j)/h;
            if (!isfinite(div)) fail("divergencia nao finita nas faces");
            sum_sq+=div*div;
            peak=fmax(peak,fabs(div));
            if (disk_faces[cell(i,j)]) surface_peak=fmax(surface_peak,fabs(div));
        }
    }
    double *values=balance[step-1];
    values[0]=(double)step/HZ;
    values[1]=1e4*h*flow;
    values[2]=-1e4*h*blocked_faces*wall_u;
    values[3]=sqrt(sum_sq/wet_cells);
    values[4]=peak;
    values[5]=surface_peak;
}

/* Um instante de saida pode ficar entre passos. Para o corante, cada
 * extremo e primeiro transportado conservativamente para a mascara da
 * imagem. A combinacao linear preserva a massa interpolada entre extremos.
 * Para u,v, so se misturam amostras de agua. Uma celula solida recebe a
 * velocidade rigida nesse instante. As imagens nunca realimentam o solver.
 * A adveccao de MacCormack com limitador pode alterar a massa total de corante.
 * A transferencia quando a esfera cobre agua tem um balanco independente. */
static void write_frame(int number, const State *a, const State *b,
                        Disk pa, Disk pb, double mix)
{
    const double t=(double)number/FPS, wall=speed_at(t);
    const Disk p=disk_at(t);
    const double *d0=a->d, *d1=b->d;
    if (mix<1.0 && pa.x0!=p.x0) {
        memcpy(frame_d0,d0,sizeof(frame_d0)); redistribute(frame_d0,pa,p); d0=frame_d0;
    }
    if (pb.x0!=p.x0) {
        memcpy(frame_d1,d1,sizeof(frame_d1)); redistribute(frame_d1,pb,p); d1=frame_d1;
    }
    for (int j=1; j<=NY; ++j) for (int i=1; i<=NX; ++i) {
        const int k=cell(i,j), q=(j-1)*NX+i-1;
        double u, v, d;
        if (inside(p,i,j)) { u=wall; v=0.0; d=0.0; }
        else {
            const double w=inside(pa,i,j) ? 1.0 : (inside(pb,i,j) ? 0.0 : mix);
            u=(1.0-w)*a->u[k]+w*b->u[k];
            v=(1.0-w)*a->v[k]+w*b->v[k];
            d=(1.0-mix)*d0[k]+mix*d1[k];
        }
        if (!isfinite(u) || !isfinite(v) || !isfinite(d) || d<0.0) {
            fprintf(stderr,"F%03d, (%d,%d): u=%g, v=%g, d=%.17g\n",number,i,j,u,v,d);
            fail("valor invalido antes de exportar a imagem");
        }
        frame_data[q]=u; frame_data[NX*NY+q]=v; frame_data[2*NX*NY+q]=d;
    }
    fpos_t face_position;
    if (fgetpos(output,&face_position) || fsetpos(output,&frame_positions[number-1]))
        fail("posicao da imagem no MAT");
    put_bytes(frame_data,sizeof(frame_data));
    if (fsetpos(output,&face_position)) fail("posicao das faces no MAT");
}

int main(void)
{
    const uint32_t one=1;
    if (*(const unsigned char *)&one!=1 || sizeof(double)!=8 ||
        FLT_RADIX!=2 || DBL_MANT_DIG!=53 || DBL_MAX_EXP!=1024)
        fail("o escritor MAT requer IEEE 754 little-endian (PC x64)");
    if (fabs(box_y/NY-h_cell)>1e-12*h_cell) fail("as celulas tem de ser quadradas");
    init_disk_shape();
    State *a=&states[0], *b=&states[1];
    Disk before=disk_at(0.0);
    initialize_state(a,before);
    const double initial=dye_integral(a->d);
    dye_reference=initial;  /* referencia da correcao global */
#ifdef _WIN32
    const unsigned long pid=(unsigned long)GetCurrentProcessId();
#else
    const unsigned long pid=(unsigned long)getpid();
#endif
    snprintf(part_name,sizeof(part_name),"esfera_50x25_v3_rho_global-%lu.mat.part",pid);
    output=fopen(part_name,"wb");
    if (!output) fail("nao foi possivel criar o MAT na pasta de execucao");
    mat_header(); write_viewer(); write_metadata(); reserve_frames();
    int frame=1;
    printf("%d x %d (%.0f x %.0f cm, h = %.5f mm) | disco de %d celulas de diametro, U = %.5f m/s\n",
           NX,NY,100*box_x,100*box_y,1000*h_cell,DIAMETER,disk_speed());
    printf("adveccao MacCormack (d, u, v) | dt %.3f s | %d imagens/s | saida: %s\n",
           1.0/HZ,FPS,final_name);
    printf("Gauss-Seidel por projecao: %d nos primeiros e ultimos %d passos de movimento,\n"
           "%d no resto, sempre com warm start; %d por difusao (u, v, d). Movimento entre 0 e %.2f s, fim aos %d s.\n",
           TRANSIENT_SWEEPS,TRANSIENT_STEPS,WARM_SWEEPS,DIFFUSION_SWEEPS,move_time,SECONDS);
    fflush(stdout);
    for (int step=1; step<=HZ*SECONDS; ++step) {
        const double t=(double)step/HZ;
        const Disk now=disk_at(t);
        const double middle=(step-0.5)/HZ;
        const int transient=transient_step(step);
        const int sweeps=transient ? TRANSIENT_SWEEPS : WARM_SWEEPS;
        double *dc=dye_balance[step-1];
        dc[DC_TIME]=t;
        advance(a,b,before,disk_at(middle),now,1.0/HZ,speed_at(middle),speed_at(t),
                sweeps,dc);
        write_faces(step,now,speed_at(t));
        while (frame<=FRAMES && frame*HZ<=step*FPS) {
            const double mix=(double)(frame*HZ-(step-1)*FPS)/FPS;
            write_frame(frame,a,b,before,now,mix);
            ++frame;
        }
        State *swap=a; a=b; b=swap; before=now;
        printf("Passo %d/%d | t = %.2f s | GS %d warm | Q = %.5f cm2/s (ref %.2f) | div rms = %.3g | div max = %.3g s^-1 | correcao global x%.6f\n",
               step,HZ*SECONDS,t,sweeps,balance[step-1][1],
               balance[step-1][2],balance[step-1][3],balance[step-1][4],global_factor);
        fflush(stdout);
    }
    if (frame!=FRAMES+1) fail("numero de imagens incorreto");
    const uint32_t bdims[2]={BALANCE_ROWS,HZ*SECONDS};
    matrix_header("balanco",6,9,bdims,2,(uint32_t)sizeof(balance));
    put_bytes(balance,sizeof(balance));
    const uint32_t cdims[2]={DC_ROWS,HZ*SECONDS};
    matrix_header("balanco_corante",6,9,cdims,2,(uint32_t)sizeof(dye_balance));
    put_bytes(dye_balance,sizeof(dye_balance));
    const int close_error=fclose(output);
    output=NULL;
    if (close_error) { remove(part_name); fail("falha ao fechar o ficheiro MAT"); }
#ifdef _WIN32
    if (!MoveFileExA(part_name,final_name,MOVEFILE_REPLACE_EXISTING))
#else
    if (rename(part_name,final_name)!=0)
#endif
    {
        fprintf(stderr,"Dados completos em %s.\n",part_name);
        fail("feche esfera_50x25_v3_rho_global.mat e mude o nome do temporario para esfera_50x25_v3_rho_global.mat");
    }
    printf("esfera_50x25_v3_rho_global.mat: %d imagens. Integral de d (m2), inicial %.9g, final %.9g.\n",
           FRAMES,initial,dye_integral(a->d));
    printf("Maior erro de massa numa redistribuicao da esfera: %.3g m2.\n",
           max_remap_error*h_cell*h_cell);
    puts("Scilab: loadmatfile(\"esfera_50x25_v3_rho_global.mat\",\"animar\"); execstr(animar);");
    return EXIT_SUCCESS;
}
