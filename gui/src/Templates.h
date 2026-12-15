// Templates.h — шаблоны для «Новый проект»: обычный самолёт, квадрокоптер, tilt-rotor.
// Это стартовые модели для правки пользователем, а не данные конкретного аппарата.
#pragma once
#include <QString>
#include <vector>

#include "vtol/engine.hpp"

namespace vtol::gui {

struct ProjectTemplate {
    QString title;
    QString description;
    Project project;
};

std::vector<ProjectTemplate> projectTemplates();

}  // namespace vtol::gui
