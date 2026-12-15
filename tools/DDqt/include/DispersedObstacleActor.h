/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_DispersedObstacleActor_H_
#define model_DispersedObstacleActor_H_

#include <array>
#include <filesystem>
#include <map>
#include <string>
#include <vector>

#include <QWidget>
#include <QGridLayout>
#include <QGroupBox>
#include <QCheckBox>
#include <QComboBox>
#include <QSpinBox>
#include <QSlider>
#include <QLineEdit>
#include <QLabel>
#include <QPushButton>
#include <QColor>

#include <vtkSmartPointer.h>
#include <vtkPolyData.h>
#include <vtkPolyDataMapper.h>
#include <vtkPointGaussianMapper.h>
#include <vtkActor.h>
#include <vtkRenderer.h>
#include <vtkGenericOpenGLRenderWindow.h>

namespace model
{
    struct DispersedObstacleActor : public QWidget
    {
        Q_OBJECT

    public:
        struct Obstacle
        {
            std::string species;
            std::array<double,3> P;
            double radius;
        };

        static std::vector<Obstacle> readFile(const std::string& fileName);
        static std::filesystem::path findFile(const std::vector<std::string>& folders,const size_t& frameID);
        static vtkSmartPointer<vtkPolyData> polyData(const std::vector<Obstacle>& obstacles,const std::map<std::string,QColor>& visibleColors);
        static void setSphereShader(vtkPointGaussianMapper* const mapper);

        DispersedObstacleActor(vtkGenericOpenGLRenderWindow* const,vtkRenderer* const,const std::vector<std::string>& folders_in);
        void updateConfiguration(const size_t& frameID);
        size_t numberOfObstacles() const;
        size_t numberOfDisplayedObstacles() const;

    private slots:
        void modify();
        void updateDisplay();

    private:
        struct SpeciesRow
        {
            QCheckBox* show;
            QPushButton* color;
            QLabel* count;
        };

        vtkGenericOpenGLRenderWindow* const renderWindow;
        const std::vector<std::string> folders;
        QGridLayout* mainLayout;
        QCheckBox* showObstacles;
        QGroupBox* obstacleBox;
        QComboBox* styleBox;
        QSpinBox* pointSizeBox;
        QLineEdit* radiusScaleEdit;
        QSlider* opacitySlider;
        QGroupBox* speciesBox;
        QGridLayout* speciesLayout;
        QLabel* status;
        std::map<std::string,SpeciesRow> speciesRows;
        std::vector<Obstacle> obstacles;
        std::filesystem::path loadedFile;
        std::filesystem::file_time_type loadedTime;
        vtkSmartPointer<vtkPolyData> displayed;
        vtkSmartPointer<vtkPolyDataMapper> pointMapper;
        vtkSmartPointer<vtkActor> pointActor;
        vtkSmartPointer<vtkPointGaussianMapper> sphereMapper;
        vtkSmartPointer<vtkActor> sphereActor;

        void applySettings();
        void updateSpeciesRows();
        static QColor defaultColor(const std::string& name,const size_t& k);
        static void setButtonColor(QPushButton* const button,const QColor& color);
    };
}
#endif
