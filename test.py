# LAB3b - uOscilloscope
# Compativel com Python (simulador) e MicroPython (ESP32).
import math
import T_Display

# Configuracao do grupo (preencher antes de fazer upload).
CODIGO_GRUPO = "04.0004"   # Opcional: preenche automaticamente o campo CODE.
EMAILS = "mateus.lopes.pinto@tecnico.ulisboa.pt"         # Enderecos separados por virgulas.

# Display e escalas.
N = 240
LARGURA = 240
ALTURA = 135
ALTURA_TEXTO = 16
ALTURA_GRELHA = ALTURA - ALTURA_TEXTO
NX, NY = 10, 6
ESCALAS_V = (1, 2, 5, 10)
ESCALAS_T = (5, 10, 20, 50)

# Caracteristica nominal da figura 2: Vadc = a*D + b.
ADC_A = 0.00044028
ADC_B = 0.091455
VREF = 1.0
FATOR = 1 / 29.3

# Exemplo de formato : (tensao_medida no mult, media_adc (duplo clc no b1)).
# Enquanto vazia, usa-se a caracteristica nominal do guiao.
CALIBRACAO = [(-10.665,1198.607),(-5.023,1630.556),(0.001,2016.495),(5.017,2410.823),(10.040,2802.042)]


def ajustar_adc(pontos):
    """Regressao linear Vadc = a*D + b a partir das medicoes DC."""
    if len(pontos) < 2:
        raise ValueError("Sao necessarios pelo menos dois pontos de calibracao")
    d_media = sum(p[1] for p in pontos) / len(pontos)
    v_media = sum(VREF + FATOR*p[0] for p in pontos) / len(pontos)
    numerador = 0.0
    denominador = 0.0
    for vin, d in pontos:
        v_adc = VREF + FATOR*vin
        numerador += (d-d_media)*(v_adc-v_media)
        denominador += (d-d_media)**2
    if denominador == 0:
        raise ValueError("Os valores ADC da calibracao sao todos iguais")
    a = numerador / denominador
    b = v_media - a*d_media
    return a, b


def adc_para_volt(d, a=ADC_A, b=ADC_B):
    """Converte o codigo digital do ADC na tensao de entrada (Vin)."""
    return (a*d + b - VREF) / FATOR


def medicoes(pontos):
    n = len(pontos)
    vmax = max(pontos)
    vmin = min(pontos)
    vav = sum(pontos) / n
    vrms = math.sqrt(sum(v*v for v in pontos) / n)
    return vmax, vmin, vav, vrms


def dft(pontos):
    """Espetro unilateral: N/2+1 amplitudes, incluindo DC e Nyquist."""
    n = len(pontos)
    metade = n // 2
    espectro = [0.0] * (metade + 1)
    espectro[0] = abs(sum(pontos)) / n
    # Para cada k, calcula Re(Xk) e Im(Xk). Usa a recorrencia do seno
    # e cosseno para evitar duas chamadas trigonometricas por amostra.
    for k in range(1, metade):
        angulo = 2*math.pi*k/n
        c, s = math.cos(angulo), math.sin(angulo)
        cn, sn = 1.0, 0.0
        real, imag = 0.0, 0.0
        for v in pontos:
            real += v*cn
            imag -= v*sn
            cn, sn = cn*c-sn*s, sn*c+cn*s
        espectro[k] = 2*math.sqrt(real*real + imag*imag) / n
    # Nyquist: cos(pi*j) = (-1)**j; sin(pi*j) = 0.
    nyquist = 0.0
    for j in range(n):
        if j % 2 == 0:
            nyquist += pontos[j]
        else:
            nyquist -= pontos[j]
    espectro[metade] = abs(nyquist) / n
    return espectro


class Osciloscopio:
    def __init__(self, tft):
        self.tft = tft
        self.iv = 2  # 5 V/div
        self.it = 1  # 10 ms/div
        self.x = list(range(N))
        self.pontos = []
        self.delta_t = 0.0
        self.a, self.b = ADC_A, ADC_B
        if CALIBRACAO:
            self.a, self.b = ajustar_adc(CALIBRACAO)
        print("Vadc = %.9f*D + %.9f" % (self.a, self.b))

    def desenhar_grelha(self, frequencia=False):
        tft = self.tft
        escala_v = ESCALAS_V[self.iv]
        if frequencia:
            escala_v = escala_v / 2
            escala_h = "%gHz/" % (1 / (2*self.delta_t*NX))
        else:
            escala_h = "%dms/" % ESCALAS_T[self.it]
        tft.display_set(tft.BLACK, 0, 0, LARGURA, ALTURA)
        # A origem das coordenadas e o canto inferior esquerdo.
        # A faixa inferior y=0..15 segue as figuras das paginas 18-19.
        tft.display_write_grid(0, ALTURA_TEXTO, LARGURA, ALTURA_GRELHA,
                               NX, NY, not frequencia, tft.GREY1, tft.GREY2)
        tft.display_write_str(tft.Arial16, "%gV/" % escala_v, 0, 0)
        tft.display_write_str(tft.Arial16, escala_h, 104, 0)
        tft.set_wifi_icon(224, 0)
        return escala_v

    def desenhar_sinal(self, valores, vmin, vmax, cor):
        y = []
        for v in valores:
            # Converter volts para pixeis; limitar apenas o desenho.
            # As amostras originais nao sao alteradas pela saturacao visual.
            pixel = ALTURA_TEXTO + round((v-vmin)*(ALTURA_GRELHA-1)/(vmax-vmin))
            pixel = max(ALTURA_TEXTO, min(ALTURA-1, pixel))
            y.append(pixel)
        self.tft.display_nline(cor, self.x, y)

    def adquirir(self):
        escala_v = self.desenhar_grelha(False)
        tempo_ms = NX * ESCALAS_T[self.it]
        self.delta_t = tempo_ms / (1000*N)
        adc = self.tft.read_adc(N, tempo_ms)
        self.pontos = [adc_para_volt(adc[i], self.a, self.b) for i in range(N)]
        limite = NY*escala_v/2
        self.desenhar_sinal(self.pontos, -limite, limite, self.tft.YELLOW)
        print("Aquisicao: %d pontos, %d ms, fs=%.1f Hz" % (N, tempo_ms, 1/self.delta_t))

    def mostrar_espectro(self):
        # Nao faz nova aquisicao: usa a ultima forma de onda guardada.
        espectro = dft(self.pontos)
        escala_v = self.desenhar_grelha(True)
        # P0=P1=Xss0, P2=P3=Xss1, ...; exclui Nyquist do desenho.
        pixels = [espectro[i//2] for i in range(N)]
        self.desenhar_sinal(pixels, 0, NY*escala_v, self.tft.MAGENTA)
        print("Espectro: df=%.1f Hz; Nyquist=%.1f Hz" %
              (1/(N*self.delta_t), 1/(2*self.delta_t)))

    def enviar_email(self):
        vmax, vmin, vav, vrms = medicoes(self.pontos)
        corpo = ("Vmax = %.3f V\nVmin = %.3f V\nVav = %.3f V\nVrms = %.3f V"
                 % (vmax, vmin, vav, vrms))
        print(corpo)
        if EMAILS.strip():
            # A biblioteca gera o CSV com colunas tempo (s) e tensao (V).
            self.tft.send_mail(self.delta_t, self.pontos, corpo, EMAILS)
        else:
            print("Preencher EMAILS no inicio de main.py para enviar o CSV.")

    def medir_adc_medio(self):
        """Extra: botao 1 duplo clique, para ajudar na calibracao DC."""
        tft = self.tft
        tft.display_set(tft.BLACK)
        tft.display_write_str(tft.Arial16, "Calibracao ADC", 4, 105)
        tft.display_write_str(tft.Arial16, "A medir 10000 pontos...", 4, 70)
        soma = 0
        for _ in range(100):
            adc = tft.read_adc(100, 50)
            # A biblioteca retorna um buffer de 240; apenas 100 sao novos.
            for i in range(100):
                soma += adc[i]
        media = soma / 10000
        tft.display_set(tft.BLACK)
        tft.display_write_str(tft.Arial16, "Calibracao ADC", 4, 105)
        tft.display_write_str(tft.Arial16, "D medio = %.3f" % media, 4, 70)
        tft.display_write_str(tft.Arial16, "10000 pontos", 4, 45)
        tft.display_write_str(tft.Arial16, "B1: voltar ao sinal", 4, 16)
        tft.set_wifi_icon(224, 0)
        print("ADC medio (10000 pontos): %.4f" % media)
        return media

    def executar(self):
        self.adquirir()
        tft = self.tft
        while tft.working():
            botao = tft.readButton()
            if botao == tft.BUTTON1_SHORT:
                self.adquirir()
            elif botao == tft.BUTTON1_LONG:
                self.enviar_email()
            elif botao == tft.BUTTON2_SHORT:
                self.iv = (self.iv + 1) % len(ESCALAS_V)
                self.adquirir()
            elif botao == tft.BUTTON2_LONG:
                self.it = (self.it + 1) % len(ESCALAS_T)
                self.adquirir()
            elif botao == tft.BUTTON2_DCLICK:
                self.mostrar_espectro()
            elif botao == tft.BUTTON1_DCLICK:
                self.medir_adc_medio()


if __name__ == "__main__":
    tft = T_Display.TFT(CODIGO_GRUPO)
    Osciloscopio(tft).executar()
