"""Одноосная модель смеси с историей осаждения коллагена и эластина."""

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Fiber:
    """Объёмная доля, предрастяжение, жёсткость (кПа) и константы оборота."""

    fraction: float
    prestretch: float
    stiffness: float
    production_rate: float
    removal_rate: float
    alpha: float = 0.0


@dataclass(frozen=True)
class Solution:
    """Парциальные объёмы на единицу V₀, напряжения Коши в кПа и темп синтеза."""

    collagen_volume: np.ndarray
    elastin_volume: np.ndarray
    matrix_volume: np.ndarray
    collagen_stress: np.ndarray
    elastin_stress: np.ndarray
    matrix_stress: np.ndarray
    collagen_production: np.ndarray

    @property
    def total_volume(self):
        return self.collagen_volume + self.elastin_volume + self.matrix_volume

    @property
    def total_stress(self):
        return self.collagen_stress + self.elastin_stress + self.matrix_stress


def _constant_production_volume(time, fiber):
    rate = fiber.removal_rate
    if rate == 0:
        return fiber.fraction * (1.0 + fiber.production_rate * time)
    remaining = np.exp(-rate * time)
    integrated_survival = -np.expm1(-rate * time) / rate
    return fiber.fraction * (remaining + fiber.production_rate * integrated_survival)


def _interval_weights(width, rate):
    """Интегралы линейных базисов интервала с экспонентой выживания."""
    z = width * rate
    left = np.empty_like(z)
    total = np.empty_like(z)
    small = z < 1e-3
    x = z[small]
    left[small] = 0.5 - x / 3 + x**2 / 8 - x**3 / 30
    total[small] = 1 - x / 2 + x**2 / 6 - x**3 / 24
    x = z[~small]
    total[~small] = -np.expm1(-x) / x
    left[~small] = (total[~small] - np.exp(-x)) / x
    return width * left, width * (total - left)


def _history_weights(time, index, rate, interval_weights):
    left, right = interval_weights
    survival = np.exp(-rate * (time[index] - time[1:index + 1]))
    weights = np.zeros(index + 1)
    weights[:-1] += left[:index] * survival
    weights[1:] += right[:index] * survival
    return weights


def _fiber_numerator(fiber, volumes, stretches, production, weights, old_volume, exponent, preload):
    """Суммирует напряжения когорт с весами в единицах начального объёма."""
    if np.any(volumes <= 0):
        raise FloatingPointError("Для расчёта роста парциальный объём волокон должен быть положительным")
    elastic = fiber.prestretch * (stretches[-1] / stretches) * (volumes / volumes[-1])**exponent

    with np.errstate(over="raise", invalid="raise"):
        squared = elastic**2
        strain = squared - 1
        stress = 4 * fiber.stiffness * squared * strain * np.exp(fiber.alpha * strain**2)
        old_squared = (elastic[0] * preload)**2
        old_strain = old_squared - 1
        old_stress = 4 * fiber.stiffness * old_squared * old_strain * np.exp(
            fiber.alpha * old_strain**2
        )
        return old_volume * old_stress + weights @ (production * stress)


def simulate(
    time,
    stretch,
    collagen: Fiber,
    elastin: Fiber,
    *,
    matrix_stiffness: float,
    matrix_fraction: float | None = None,
    gamma: float = 1.0,
    feedback_gain: float | None = None,
    initial_stretch_ratio: float = 1.0,
) -> Solution:
    """Решает модель на заданной сетке времени, начинающейся с нуля.

    Волокна имеют осевое направление. Упругое растяжение матрицы равно
    заданному растяжению, боковые грани свободны. Для когорты из 0⁻
    initial_stretch_ratio равен отношению растяжений после и до скачка.
    При None синтез коллагена постоянен. При числовом feedback_gain,
    включая 0, базовый синтез пропорционален текущему объёму коллагена.
    """
    t = np.asarray(time, dtype=float)
    stretches = np.asarray(stretch, dtype=float)
    if t.ndim != 1 or t.size == 0 or t[0] != 0 or not np.all(np.isfinite(t)):
        raise ValueError("Нужна конечная одномерная сетка времени от нуля")
    steps = np.diff(t)
    if np.any(steps <= 0):
        raise ValueError("Временная сетка должна строго возрастать")
    if stretches.shape != t.shape or not np.all(np.isfinite(stretches) & (stretches > 0)):
        raise ValueError("Задайте положительное растяжение в каждом узле времени")
    if matrix_fraction is None:
        matrix_fraction = 1.0 - collagen.fraction - elastin.fraction
    if (
        not np.isfinite(matrix_stiffness) or matrix_stiffness < 0
        or not np.isfinite(matrix_fraction) or matrix_fraction < 0
        or not np.isclose(collagen.fraction + elastin.fraction + matrix_fraction, 1, atol=1e-12, rtol=0)
        or not np.isfinite(gamma) or 1 + 2 * gamma == 0
        or not np.isfinite(initial_stretch_ratio) or initial_stretch_ratio <= 0
    ):
        raise ValueError("Проверьте начальные доли, жёсткость матрицы, γ и начальный скачок")
    if feedback_gain is not None and (not np.isfinite(feedback_gain) or feedback_gain < 0):
        raise ValueError("Коэффициент обратной связи должен быть конечным и неотрицательным")
    for fiber in (collagen, elastin):
        params = (fiber.fraction, fiber.prestretch, fiber.stiffness,
                  fiber.production_rate, fiber.removal_rate, fiber.alpha)
        if not np.all(np.isfinite(params)) or min(params) < 0 or min(params[:2]) <= 0:
            raise ValueError("Проверьте долю, предрастяжение, жёсткость и кинетику волокон")

    exponent = 1 / (1 + 2 * gamma)
    jc = _constant_production_volume(t, collagen)
    je = _constant_production_volume(t, elastin)
    jg = np.full(t.size, matrix_fraction)
    pc = np.full(t.size, collagen.production_rate * collagen.fraction, dtype=float)
    pe = np.full(t.size, elastin.production_rate * elastin.fraction, dtype=float)
    sc, se, sg = np.empty(t.size), np.empty(t.size), np.empty(t.size)
    old_c = collagen.fraction * np.exp(-collagen.removal_rate * t)
    old_e = elastin.fraction * np.exp(-elastin.removal_rate * t)
    intervals_c = _interval_weights(steps, collagen.removal_rate)
    intervals_e = _interval_weights(steps, elastin.removal_rate)

    for i, current in enumerate(t):
        past = slice(i + 1)
        lam = stretches[past]
        wc = _history_weights(t, i, collagen.removal_rate, intervals_c)
        we = _history_weights(t, i, elastin.removal_rate, intervals_e)
        matrix_and_elastin = je[i] + jg[i]

        if i > 0 and feedback_gain is not None:
            surviving_c = old_c[i] + wc[:-1] @ pc[:i]
            pc[i] = pc[i - 1]
            for _ in range(100):
                jc[i] = surviving_c + wc[i] * pc[i]
                numerator = _fiber_numerator(
                    collagen, jc[past], lam, pc[past], wc, old_c[i], exponent, initial_stretch_ratio
                )
                sc[i] = numerator / (jc[i] + matrix_and_elastin)
                response = 1.0
                if feedback_gain > 0:
                    response += feedback_gain * (sc[i] / sc[0] - 1)
                if response < 0:
                    raise ValueError(f"Множитель синтеза отрицателен при t={current:g}")
                source = collagen.production_rate * jc[i] * response
                if abs(pc[i] - source) <= 1e-12 + 1e-10 * abs(source):
                    break
                pc[i] = source
            else:
                raise RuntimeError(f"Не сошлась итерация синтеза при t={current:g}")
        else:
            numerator = _fiber_numerator(
                collagen, jc[past], lam, pc[past], wc, old_c[i], exponent, initial_stretch_ratio
            )
            sc[i] = numerator / (jc[i] + matrix_and_elastin)
            if i == 0 and feedback_gain and sc[0] <= 0:
                raise ValueError("Для обратной связи нужно положительное начальное напряжение коллагена")

        total = jc[i] + matrix_and_elastin
        se[i] = _fiber_numerator(
            elastin, je[past], lam, pe[past], we, old_e[i], exponent, initial_stretch_ratio
        ) / total
        sg[i] = 2 * matrix_stiffness * jg[i] / total * (lam[-1]**2 - 1 / lam[-1])

    return Solution(jc, je, jg, sc, se, sg, pc)
