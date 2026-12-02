"""LAB3b: osciloscópio de um canal para o módulo IoT e o simulador."""

import math
import T_Display

WIDTH = 240
HEIGHT = 135
STATUS_HEIGHT = 16
GRID_HEIGHT = HEIGHT - STATUS_HEIGHT
X_DIVISIONS = 10
Y_DIVISIONS = 6

VOLTS_PER_DIV = (1, 2, 5, 10)
MS_PER_DIV = (5, 10, 20, 50)
EMAIL_RECIPIENTS = ""  # Endereços do grupo, separados por vírgulas.

# V_ADC = ADC_SLOPE * D + ADC_OFFSET. Substituir após calibração.
ADC_SLOPE = 0.00044028
ADC_OFFSET = 0.091455
REFERENCE_V = 1.0
DIVIDER = 1 / 29.3


def adc_to_volts(code):
    return (ADC_SLOPE * code + ADC_OFFSET - REFERENCE_V) / DIVIDER


def measurements(samples):
    count = len(samples)
    return (max(samples), min(samples), sum(samples) / count,
            math.sqrt(sum(value * value for value in samples) / count))


def one_sided_dft(samples):
    """Calcula N/2+1 amplitudes em volts para N par."""
    count = len(samples)
    result = [0.0] * (count // 2 + 1)
    result[0] = abs(sum(samples)) / count
    for k in range(1, count // 2):
        omega = 2 * math.pi * k / count
        step_cos = math.cos(omega)
        step_sin = math.sin(omega)
        cos_n, sin_n = 1.0, 0.0
        real, imag = 0.0, 0.0
        for value in samples:
            real += value * cos_n
            imag -= value * sin_n
            cos_n, sin_n = (cos_n * step_cos - sin_n * step_sin,
                            sin_n * step_cos + cos_n * step_sin)
        result[k] = 2 * math.sqrt(real * real + imag * imag) / count
    result[-1] = abs(sum(samples[::2]) - sum(samples[1::2])) / count
    return result


class Oscilloscope:
    def __init__(self, tft):
        self.tft = tft
        self.vertical = VOLTS_PER_DIV.index(5)
        self.horizontal = MS_PER_DIV.index(10)
        self.x_pixels = list(range(WIDTH))
        self.samples = []
        self.dt = 0.0

    def draw_grid(self, spectrum):
        tft = self.tft
        volts_per_div = VOLTS_PER_DIV[self.vertical]
        ms_per_div = MS_PER_DIV[self.horizontal]
        if spectrum:
            volts_per_div /= 2
            horizontal_label = "%gHz/" % (0.5 / (self.dt * X_DIVISIONS))
        else:
            horizontal_label = "%dms/" % ms_per_div

        tft.display_set(tft.BLACK, 0, 0, WIDTH, HEIGHT)
        tft.display_write_grid(0, STATUS_HEIGHT, WIDTH, GRID_HEIGHT,
                               X_DIVISIONS, Y_DIVISIONS, not spectrum)
        tft.display_write_str(tft.Arial16, "%gV/" % volts_per_div, 1, 0)
        tft.display_write_str(tft.Arial16, horizontal_label, 104, 0)
        tft.set_wifi_icon(WIDTH - 16, 0)
        return volts_per_div

    def draw_trace(self, values, min_volts, span_volts, color):
        # A saturação gráfica preserva as amostras usadas na DFT e no CSV.
        top = HEIGHT - 1
        pixels_per_volt = (GRID_HEIGHT - 1) / span_volts
        pixels = []
        for value in values:
            y = STATUS_HEIGHT + round((value - min_volts) * pixels_per_volt)
            pixels.append(max(STATUS_HEIGHT, min(top, y)))
        self.tft.display_nline(color, self.x_pixels, pixels)

    def capture(self):
        volts_per_div = self.draw_grid(False)
        duration_ms = X_DIVISIONS * MS_PER_DIV[self.horizontal]
        raw = self.tft.read_adc(WIDTH, duration_ms)
        self.samples = [adc_to_volts(raw[n]) for n in range(WIDTH)]
        self.dt = duration_ms / (1000 * WIDTH)
        span = Y_DIVISIONS * volts_per_div
        self.draw_trace(self.samples, -span / 2, span, self.tft.YELLOW)

    def show_spectrum(self):
        spectrum = one_sided_dft(self.samples)
        volts_per_div = self.draw_grid(True)
        # Dois píxeis por bin. O bin de Nyquist fica fora da grelha.
        self.draw_trace((spectrum[x // 2] for x in self.x_pixels), 0,
                        Y_DIVISIONS * volts_per_div, self.tft.MAGENTA)

    def email_capture(self):
        if not EMAIL_RECIPIENTS:
            print("Configure EMAIL_RECIPIENTS em main.py.")
            return
        body = "Vmax = %.3f V\nVmin = %.3f V\nVav = %.3f V\nVrms = %.3f V"
        self.tft.send_mail(self.dt, self.samples, body % measurements(self.samples),
                           EMAIL_RECIPIENTS)

    def run(self):
        self.capture()
        tft = self.tft
        while tft.working():
            button = tft.readButton()
            if button == tft.BUTTON1_SHORT:
                self.capture()
            elif button == tft.BUTTON1_LONG:
                self.email_capture()
            elif button == tft.BUTTON2_SHORT:
                self.vertical = (self.vertical + 1) % len(VOLTS_PER_DIV)
                self.capture()
            elif button == tft.BUTTON2_LONG:
                self.horizontal = (self.horizontal + 1) % len(MS_PER_DIV)
                self.capture()
            elif button == tft.BUTTON2_DCLICK:
                self.show_spectrum()


if __name__ == "__main__":
    Oscilloscope(T_Display.TFT()).run()
