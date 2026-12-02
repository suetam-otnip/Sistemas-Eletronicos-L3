# LAB3b - uOscilloscope
# Compativel com Python (simulador) e MicroPython (ESP32).
import math
import time
import T_Display

# Configuracao do grupo (preencher antes de fazer upload).
CODIGO_GRUPO = ""   # Opcional: preenche automaticamente o campo CODE.
EMAILS = ""         # Enderecos separados por virgulas.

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

# Calibracao opcional: preencher com os cinco pares (Vin medido, ADC medio).
# Exemplo de formato (sem valores inventados): (tensao_medida, media_adc).
# Enquanto estiver vazia, usa-se a caracteristica nominal do guiao.
CALIBRACAO = []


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


# Intervalo minimo entre inicios de aquisicao continua (ms).
RUN_INTERVALO = 500
TRIGGER_MODOS = ("OFF", "AUTO", "NORMAL")
TRIGGER_FLANCOS = ("RISING", "FALLING")


def agora_ms():
    if hasattr(time, "ticks_ms"):
        return time.ticks_ms()
    return int(time.monotonic() * 1000)


def diferenca_ms(a, b):
    if hasattr(time, "ticks_diff"):
        return time.ticks_diff(a, b)
    return a - b


def indice_trigger(pontos, nivel, flanco, histerese):
    """Primeiro cruzamento valido (sem rodar nem concatenar amostras)."""
    sinal = 1 if flanco == "RISING" else -1
    anterior = sinal * (pontos[0] - nivel)
    armado = anterior <= -histerese
    for i in range(1, len(pontos)):
        atual = sinal * (pontos[i] - nivel)
        if atual <= -histerese:
            armado = True
        if armado and anterior <= 0 and atual >= 0 and atual > anterior:
            return i
        anterior = atual
    return None


def frequencia_medida(pontos, dt):
    """Estima f por passagens ascendentes interpoladas pelo nivel medio."""
    minimo, maximo = min(pontos), max(pontos)
    vpp = maximo - minimo
    # Menos de ~4 codigos ADC: ruido/quantizacao, nao medir frequencia.
    if dt <= 0 or vpp < 0.05:
        return None
    nivel = (minimo + maximo) / 2
    histerese = max(0.025, 0.05*vpp)
    armado = pontos[0] <= nivel-histerese
    cruzamentos = []
    for i in range(1, len(pontos)):
        p, q = pontos[i-1], pontos[i]
        if q <= nivel-histerese:
            armado = True
        if armado and p <= nivel <= q and q > p:
            cruzamentos.append(i-1 + (nivel-p)/(q-p))
            armado = False
    if len(cruzamentos) < 2:
        return None
    periodos = [cruzamentos[i]-cruzamentos[i-1]
                for i in range(1, len(cruzamentos))]
    periodo = sum(periodos)/len(periodos)
    # Evitar estimativas perto de Nyquist e cruzamentos inconsistentes.
    if periodo < 4 or any(abs(p-periodo) > 0.25*periodo for p in periodos):
        return None
    return 1/(periodo*dt)


class Osciloscopio:
    def __init__(self, tft):
        self.tft = tft
        self.iv, self.it = 2, 1   # 5 V/div, 10 ms/div
        self.x = list(range(N))
        self.pontos = []
        self.delta_t = 0.0
        self.tempo_captura_ms = 100
        self.a, self.b = ADC_A, ADC_B
        if CALIBRACAO:
            self.a, self.b = ajustar_adc(CALIBRACAO)
        self.modo = "SINGLE"     # SINGLE ou RUN/STOP
        self.running = False
        self.vista = "TEMPO"     # TEMPO, FOURIER, MEDICOES
        self.ecra = "SINAL"      # SINAL, MENU, AQUISICAO, TRIGGER, CALIBRACAO
        self.selecao = 0
        self.editar = False
        self.trigger_modo = "OFF"
        self.trigger_flanco = "RISING"
        self.trigger_nivel = 0.0
        self.trigger_ok = False
        self.espera_trigger = False
        self.inicio_traco = 0
        self.ultimo_inicio = agora_ms()
        self.media_adc = None
        self.espectro_cache = None
        print("Vadc = %.9f*D + %.9f" % (self.a, self.b))

    def texto(self, msg, x, y, cor=None, fundo=None):
        t = self.tft
        t.display_write_str(t.Arial16, msg, x, y,
                            t.WHITE if cor is None else cor,
                            t.BLACK if fundo is None else fundo)

    def limpar(self):
        self.tft.display_set(self.tft.BLACK, 0, 0, LARGURA, ALTURA)

    def estado(self):
        if self.modo == "SINGLE":
            return "SINGLE"
        return "RUN" if self.running else "STOP"

    def desenhar_grelha(self, frequencia=False):
        t = self.tft
        escala_v = ESCALAS_V[self.iv]
        if frequencia:
            escala_v /= 2
            escala_h = "%gHz/" % (1/(2*self.delta_t*NX))
        else:
            escala_h = "%dms/" % (self.tempo_captura_ms//NX)
        self.limpar()
        t.display_write_grid(0, ALTURA_TEXTO, LARGURA, ALTURA_GRELHA,
                             NX, NY, not frequencia, t.GREY1, t.GREY2)
        self.texto("%gV/" % escala_v, 0, 0)
        self.texto(escala_h, 49, 0)
        self.texto("SGL" if self.modo == "SINGLE" else self.estado(), 132, 0,
                   t.GREEN if self.running else t.WHITE)
        t.set_wifi_icon(224, 0)
        return escala_v

    def pixel_y(self, v, vmin, vmax):
        pixel = ALTURA_TEXTO + round((v-vmin)*(ALTURA_GRELHA-1)/(vmax-vmin))
        return max(ALTURA_TEXTO, min(ALTURA-1, pixel))

    def desenhar_sinal(self, valores, vmin, vmax, cor):
        y = [self.pixel_y(v, vmin, vmax) for v in valores]
        if len(y) >= 2:
            self.tft.display_nline(cor, self.x[:len(y)], y)
        elif y:
            self.tft.display_pixel(cor, 0, y[0])

    def capturar_hardware_trigger(self, tempo_ms):
        """ESP32: procura flanco e le 240 pontos consecutivos a partir dele.

        Usa o ADC ja configurado por T_Display, sem reconfigurar os pinos.
        O tempo de procura e limitado; devolve None se nao houver trigger.
        """
        adc = T_Display.adc1
        intervalo = int(tempo_ms*1000/N + 0.5)
        nivel = (VREF + FATOR*self.trigger_nivel-self.b)/self.a
        histerese = max(2, 0.025*FATOR/self.a)
        sinal = 1 if self.trigger_flanco == "RISING" else -1
        dados = [0]*N  # Alocar antes do disparo para nao atrasar a leitura.
        inicio = time.ticks_us()
        limite = max(100, tempo_ms)*1000
        anterior = sinal*(adc.read()-nivel)
        armado = anterior <= -histerese
        prazo = time.ticks_add(inicio, intervalo)
        while time.ticks_diff(time.ticks_us(), inicio) < limite:
            while time.ticks_diff(prazo, time.ticks_us()) > 0:
                pass
            d = adc.read()
            atual = sinal*(d-nivel)
            if atual <= -histerese:
                armado = True
            if armado and anterior <= 0 and atual >= 0 and atual > anterior:
                dados[0] = d
                # Seguir a mesma grelha temporal desde o disparo.
                for i in range(1, N):
                    prazo = time.ticks_add(prazo, intervalo)
                    while time.ticks_diff(prazo, time.ticks_us()) > 0:
                        pass
                    dados[i] = adc.read()
                return dados
            anterior = atual
            prazo = time.ticks_add(prazo, intervalo)
        return None

    def adquirir_pontos(self):
        """Atualiza a memoria apenas se a aquisicao for aceite."""
        self.ultimo_inicio = agora_ms()
        tempo_ms = NX*ESCALAS_T[self.it]
        dt = tempo_ms/(1000*N)
        indice = 0
        ok = False
        modo = self.trigger_modo
        if modo != "OFF" and getattr(T_Display, "MICROPYTHON", False) and hasattr(T_Display, "adc1"):
            raw = self.capturar_hardware_trigger(tempo_ms)
            ok = raw is not None
            if not ok and modo == "NORMAL":
                self.espera_trigger = True
                return False
            if raw is None:
                raw = self.tft.read_adc(N, tempo_ms)
            else:
                # O temporizador do ESP32 arredonda o intervalo a us inteiros.
                dt = int(tempo_ms*1000/N + 0.5)/1000000
            pontos = [adc_para_volt(raw[i], self.a, self.b) for i in range(N)]
        else:
            raw = self.tft.read_adc(N, tempo_ms)
            pontos = [adc_para_volt(raw[i], self.a, self.b) for i in range(N)]
            if modo != "OFF":
                cruzamento = indice_trigger(pontos, self.trigger_nivel,
                                            self.trigger_flanco, 0.025)
                ok = cruzamento is not None
                if not ok and modo == "NORMAL":
                    self.espera_trigger = True
                    return False
                # Simulador: apenas o sufixo continuo do bloco e desenhado.
                # Os 240 pontos originais ficam guardados para DFT/CSV/medicoes.
                if ok:
                    indice = cruzamento
        self.pontos = pontos
        self.delta_t = dt
        self.tempo_captura_ms = tempo_ms
        self.inicio_traco = indice
        self.trigger_ok = ok
        self.espera_trigger = False
        self.espectro_cache = None
        return True

    def mostrar_tempo(self):
        escala = self.desenhar_grelha(False)
        limite = NY*escala/2
        t = self.tft
        self.desenhar_sinal(self.pontos[self.inicio_traco:], -limite, limite, t.YELLOW)
        if self.trigger_modo != "OFF":
            nivel = self.trigger_nivel
            if -limite <= nivel <= limite:
                y = self.pixel_y(nivel, -limite, limite)
                # Marcador de nivel junto a margem esquerda.
                t.display_line(t.CYAN, 0, y, 7, y)
            label = "WAIT" if self.espera_trigger else ("TRIG" if self.trigger_ok else "AUTO")
            self.texto(label, 177, 0, t.CYAN)

    def mostrar_espectro(self):
        if self.espectro_cache is None:
            self.espectro_cache = dft(self.pontos)
        escala = self.desenhar_grelha(True)
        pixels = [self.espectro_cache[i//2] for i in range(N)]
        self.desenhar_sinal(pixels, 0, NY*escala, self.tft.MAGENTA)
        if self.espera_trigger:
            self.texto("WAIT", 177, 0, self.tft.CYAN)

    def mostrar_medicoes(self):
        t = self.tft
        vmax, vmin, vav, vrms = medicoes(self.pontos)
        f = frequencia_medida(self.pontos, self.delta_t)
        self.limpar()
        self.texto("MEDICOES", 3, 119, t.YELLOW)
        self.texto(self.estado(), 177, 119, t.GREEN if self.running else t.WHITE)
        linhas = ("Vmax: %.3f V" % vmax, "Vmin: %.3f V" % vmin,
                  "Vpp:  %.3f V" % (vmax-vmin), "Vav:  %.3f V" % vav,
                  "Vrms: %.3f V" % vrms,
                  "Freq: %.2f Hz" % f if f else "Freq: --",
                  "T: %.2f ms" % (1000/f) if f else "T: --")
        for i, linha in enumerate(linhas):
            self.texto(linha, 3, 101-i*16)
        # Rodape sem sobreposicao: ultima linha y=5; icon no canto direito.
        if self.espera_trigger:
            self.texto("WAIT", 177, 5, t.CYAN)
        t.set_wifi_icon(224, 0)

    def mostrar_vista(self):
        if not self.pontos:
            self.limpar()
            self.texto("A espera de trigger", 3, 65)
            return
        if self.vista == "FOURIER":
            self.mostrar_espectro()
        elif self.vista == "MEDICOES":
            self.mostrar_medicoes()
        else:
            self.mostrar_tempo()

    def adquirir(self):
        self.adquirir_pontos()
        # Se NORMAL nao disparar, conserva os pontos anteriores e sinaliza WAIT.
        self.mostrar_vista()

    def enviar_email(self):
        if not self.pontos:
            return
        vmax, vmin, vav, vrms = medicoes(self.pontos)
        corpo = ("Vmax = %.3f V\nVmin = %.3f V\nVav = %.3f V\nVrms = %.3f V"
                 % (vmax, vmin, vav, vrms))
        print(corpo)
        if EMAILS.strip():
            self.tft.send_mail(self.delta_t, self.pontos, corpo, EMAILS)
        else:
            print("Preencher EMAILS no inicio de main.py.")

    def medir_adc_medio(self):
        """Mesma calibracao da versao anterior: 100 x 100 pontos."""
        self.limpar()
        self.texto("Calibracao ADC", 4, 105)
        self.texto("A medir 10000 pontos...", 4, 70)
        soma = 0
        for _ in range(100):
            adc = self.tft.read_adc(100, 50)
            for i in range(100):
                soma += adc[i]
        self.media_adc = soma/10000
        print("ADC medio (10000 pontos): %.4f" % self.media_adc)
        self.mostrar_calibracao()
        return self.media_adc

    def mostrar_calibracao(self):
        t = self.tft
        self.limpar()
        self.texto("CALIBRACAO ADC", 3, 119, t.YELLOW)
        if self.media_adc is not None:
            self.texto("D medio = %.3f" % self.media_adc, 3, 91)
            self.texto("10000 pontos", 3, 67)
        else:
            self.texto("Aplicar tensao DC", 3, 91)
            self.texto("B1: medir ADC", 3, 67)
        self.texto("B1: medir novamente", 3, 34)
        self.texto("B1 longo: menu", 3, 12)
        t.set_wifi_icon(224, 0)

    def linhas_menu(self, titulo, opcoes, rodape):
        t = self.tft
        self.limpar()
        self.texto(titulo, 3, 119, t.YELLOW)
        for i, opcao in enumerate(opcoes):
            y = 98-19*i
            if self.selecao == i:
                cor = t.GREEN if self.editar else t.YELLOW
                t.display_set(cor, 0, y, LARGURA, 17)
                self.texto(opcao, 4, y, t.BLACK, cor)
            else:
                self.texto(opcao, 4, y)
        self.texto(rodape, 3, 0)
        t.set_wifi_icon(224, 0)

    def mostrar_menu(self):
        if self.ecra == "MENU":
            self.linhas_menu("MENU PRINCIPAL", ("Modo aquisicao", "Calibracao ADC",
                "Trigger", "Medicoes", "Voltar ao sinal"), "B1: OK  B2: navegar")
        elif self.ecra == "AQUISICAO":
            self.linhas_menu("MODO AQUISICAO", ("SINGLE", "RUN/STOP", "Voltar"),
                             "B1: OK  B2: navegar")
        elif self.ecra == "TRIGGER":
            self.linhas_menu("TRIGGER", ("Modo: "+self.trigger_modo,
                "Flanco: "+self.trigger_flanco, "Nivel: %+.1f V" % self.trigger_nivel,
                "Voltar"), "B1: OK  B2: +/-" if self.editar else "B1: OK  B2: navegar")
        elif self.ecra == "CALIBRACAO":
            self.mostrar_calibracao()

    def abrir_menu(self, ecra="MENU", selecao=0):
        self.ecra = ecra
        self.selecao = selecao
        self.editar = False
        self.mostrar_menu()

    def voltar_vista(self, vista=None):
        self.ecra = "SINAL"
        self.editar = False
        if vista is not None:
            self.vista = vista
        self.mostrar_vista()
        self.ultimo_inicio = agora_ms()

    def alterar_trigger(self, passo, rapido=False):
        if self.selecao == 0:
            i = TRIGGER_MODOS.index(self.trigger_modo)
            self.trigger_modo = TRIGGER_MODOS[(i+passo)%len(TRIGGER_MODOS)]
        elif self.selecao == 1:
            i = TRIGGER_FLANCOS.index(self.trigger_flanco)
            self.trigger_flanco = TRIGGER_FLANCOS[(i+passo)%len(TRIGGER_FLANCOS)]
        elif self.selecao == 2:
            incremento = 1.0 if rapido else 0.1
            self.trigger_nivel = round(max(-29.3, min(29.3, self.trigger_nivel+passo*incremento)), 1)
        self.espera_trigger = False
        self.trigger_ok = False
        if self.trigger_modo == "OFF":
            self.inicio_traco = 0
        self.mostrar_menu()

    def botoes_menu(self, b):
        t = self.tft
        if self.ecra == "CALIBRACAO":
            if b == t.BUTTON1_SHORT:
                self.medir_adc_medio()
            elif b == t.BUTTON1_LONG or b == t.BUTTON1_DCLICK:
                self.abrir_menu("MENU", 1)
            return
        if b == t.BUTTON1_LONG or b == t.BUTTON1_DCLICK:
            if self.ecra == "MENU":
                self.voltar_vista()
            elif self.ecra == "TRIGGER":
                self.abrir_menu("MENU", 2)
            else:
                self.abrir_menu("MENU", 0)
            return
        if self.ecra == "TRIGGER" and self.editar:
            if b == t.BUTTON1_SHORT:
                self.editar = False
                self.mostrar_menu()
            elif b == t.BUTTON2_SHORT:
                self.alterar_trigger(1)
            elif b == t.BUTTON2_DCLICK:
                self.alterar_trigger(-1)
            elif b == t.BUTTON2_LONG:
                self.alterar_trigger(1, True)
            return
        tamanho = 5 if self.ecra == "MENU" else (3 if self.ecra == "AQUISICAO" else 4)
        if b == t.BUTTON2_SHORT or b == t.BUTTON2_DCLICK:
            passo = 1 if b == t.BUTTON2_SHORT else -1
            self.selecao = (self.selecao+passo)%tamanho
            self.mostrar_menu()
        elif b == t.BUTTON1_SHORT:
            if self.ecra == "MENU":
                if self.selecao == 0:
                    self.abrir_menu("AQUISICAO", 0 if self.modo == "SINGLE" else 1)
                elif self.selecao == 1:
                    self.media_adc = None
                    self.abrir_menu("CALIBRACAO")
                elif self.selecao == 2:
                    self.abrir_menu("TRIGGER")
                elif self.selecao == 3:
                    self.voltar_vista("MEDICOES")
                else:
                    self.voltar_vista("TEMPO")
            elif self.ecra == "AQUISICAO":
                if self.selecao == 2:
                    self.abrir_menu("MENU", 0)
                else:
                    self.modo = "SINGLE" if self.selecao == 0 else "RUN/STOP"
                    self.running = self.modo == "RUN/STOP"
                    self.voltar_vista("TEMPO")
            elif self.ecra == "TRIGGER":
                if self.selecao == 3:
                    self.abrir_menu("MENU", 2)
                else:
                    self.editar = True
                    self.mostrar_menu()

    def botoes_sinal(self, b):
        t = self.tft
        if b == t.BUTTON1_SHORT:
            if self.modo == "SINGLE":
                if self.vista != "MEDICOES":
                    self.vista = "TEMPO"
                self.adquirir()
            else:
                self.running = not self.running
                if self.running:
                    self.adquirir()
                else:
                    self.mostrar_vista()
        elif b == t.BUTTON1_LONG:
            self.enviar_email()
        elif b == t.BUTTON1_DCLICK:
            self.abrir_menu()
        elif b == t.BUTTON2_SHORT:
            self.iv = (self.iv+1)%len(ESCALAS_V)
            if self.modo == "RUN/STOP" and not self.running:
                self.mostrar_vista()
            else:
                if self.vista != "MEDICOES":
                    self.vista = "TEMPO"
                self.adquirir()
        elif b == t.BUTTON2_LONG:
            self.it = (self.it+1)%len(ESCALAS_T)
            if self.modo == "RUN/STOP" and not self.running:
                # O tempo dos pontos congelados nao muda. Aplica-se ao retomar.
                self.mostrar_vista()
                self.texto("NEXT %dms/" % ESCALAS_T[self.it], 3, 119, t.CYAN)
            else:
                if self.vista != "MEDICOES":
                    self.vista = "TEMPO"
                self.adquirir()
        elif b == t.BUTTON2_DCLICK:
            self.vista = "FOURIER"
            self.mostrar_vista()

    def executar(self):
        self.adquirir()
        t = self.tft
        while t.working():
            b = t.readButton()
            if b != t.NOTHING:
                if self.ecra == "SINAL":
                    self.botoes_sinal(b)
                else:
                    self.botoes_menu(b)
            elif (self.ecra == "SINAL" and self.modo == "RUN/STOP" and self.running
                  and diferenca_ms(agora_ms(), self.ultimo_inicio) >= RUN_INTERVALO):
                self.adquirir()


if __name__ == "__main__":
    tft = T_Display.TFT(CODIGO_GRUPO)
    Osciloscopio(tft).executar()
