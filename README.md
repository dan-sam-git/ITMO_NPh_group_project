# Разработка архитектуры настольного ЯМР-релаксометра

## Структура репозитория

```
.
├── README.md               — описание репозитория
├── STATUS.md               — постановка задачи, план на семестр и журнал работ
├── marnets_store.md        — ссылки на магниты в продаже
├── articles/               — научные статьи по теме и краткие описания к ним (.md)
│   ├── 10.1016@j.jmr.2019.106578.pdf
│   │       — O'Reilly et al., 2019: 3D МРТ на магните Хальбаха с отверстием 27 см
│   ├── 10.1016@j.jmr.2019.106578.md
│   │       — краткое описание этой статьи
│   ├── Magnetic Resonance in Med - 2020 - O’Reilly - In vivo 3D brain ... .pdf
│   │       — O'Reilly et al., 2020: МРТ мозга и конечностей in vivo при 50 мТл
│   └── Magnetic Resonance in Med - 2020 - O’Reilly - In vivo 3D brain ... .md
│           — краткое описание этой статьи
├── docs/                   — проектные документы
│   ├── magnet_sizing.md    — выбор габаритов магнита и области «сканирования»
│   └── halbach_sizing.py   — расчёт вариантов магнита Хальбаха
└── HalbachOptimisation/    — внешний репозиторий
```

Внешний репозиторий: [LUMC-LowFieldMRI/HalbachOptimisation](https://github.com/LUMC-LowFieldMRI/HalbachOptimisation).
